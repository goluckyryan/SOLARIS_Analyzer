/// SolBuilder: a run's .sol files -> gen_runXXX.root in one step, with Mapping.h compiled in
/// (greatPlan Phase 3; replaces SOLARIS_DAQ/Aux/EventBuilder + armory/GeneralSort.C).
///
///   SolBuilder [options] OUT.root FILE.sol...
///     -w, --window NS     event window from the event's first hit [ns] (default 100); < 0: one hit per event
///     -T, --trace MODE    none (default) | save | fit
///     -t, --threads N     fit threads (default: all cores; only --trace fit uses threads)
///     -q, --quiet         no progress line
///         --print-mapping print the compiled-in Mapping.h and exit
///         --info FILE.root    print FILE's TMacro "info" (key = value) and "mappingSame = 1|0" (its Mapping.h
///                             text = the compiled-in one), then exit; 1 when FILE is not a SolBuilder file
///
/// Merge: one stream per board (its files _000, _001, ... read in turn), the earliest current hit taken
/// next, on equal timestamps the last board (as the DAQ EventBuilder, so the two compare event by event).
/// A board moves to its next file part only after its current part has no hit left.
/// Board = the digitizer index in the file name <exp>_<run>_<bd>_<sn>_<idx>.sol, parsed from the right
/// (an experiment name may contain '_'); every file must belong to the same experiment and run.
///
/// Exit: 0 = done; 1 = nothing written (bad arguments, Mapping.h, unreadable or PSD input);
///       2 = written, but some input was damaged (bad block header, bad length, cut-off last block).

#include <getopt.h>
#include <unistd.h>
#include <sys/stat.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <utility>
#include <thread>
#include <vector>

#include "TFile.h"
#include "TTree.h"
#include "TMacro.h"
#include "TString.h"

#include "SolReader.h"
#include "MappedEvent.h"
#include "TraceFit.h"

#ifndef SOLBUILDER_GIT
#define SOLBUILDER_GIT "unknown"
#endif

#ifndef MAPPING_TEXT
#define MAPPING_TEXT ".mapping_text.inc"
#endif
static const char * kMappingText =
#include MAPPING_TEXT
;

//^============================================================================ input files
struct InputFile {
  std::string path, exp;
  int run = -1, bd = -1, sn = -1, idx = -1;
  uint64_t size = 0;
};

static bool AllDigits(const std::string & s){
  return !s.empty() && std::all_of(s.begin(), s.end(), [](char c){ return c >= '0' && c <= '9'; });
}

/// <exp>_<run>_<bd>_<sn>_<idx>.sol, from the right.
static bool ParseName(const std::string & path, InputFile & f){
  std::string name = path.substr(path.find_last_of('/') + 1);
  if( name.size() < 5 || name.compare(name.size() - 4, 4, ".sol") != 0 ) return false;
  name.erase(name.size() - 4);
  std::vector<std::string> tok;
  for( int k = 0; k < 4; k++ ){
    size_t p = name.find_last_of('_');
    if( p == std::string::npos ) return false;
    tok.push_back(name.substr(p + 1));
    name.erase(p);
  }
  for( auto & t : tok ) if( !AllDigits(t) ) return false;
  if( name.empty() ) return false;
  f.path = path;
  f.exp = name;
  f.idx = std::stoi(tok[0]);
  f.sn  = std::stoi(tok[1]);
  f.bd  = std::stoi(tok[2]);
  f.run = std::stoi(tok[3]);
  return true;
}

//^============================================================================ counters
struct Stats {
  uint64_t blocks = 0, hits = 0;
  uint64_t unmapped = 0;      /// channel -1 in Mapping.h, board/channel outside the map, or detID with no type
  std::map<std::pair<int,int>, uint64_t> unmappedCh;   /// (board, channel) -> unmapped hits
  uint64_t repeats = 0;       /// a detector channel (same group, ID, kind) hit again in the same event
  uint64_t backward = 0;      /// a hit earlier than the one before it (unsorted input)
  uint64_t traces = 0, traceCut = 0, noTrace = 0;
  uint64_t fitted = 0, fitFailed = 0, fitNotConverged = 0;
  uint64_t events = 0;
  uint64_t firstTs = 0, lastTs = 0;
  std::vector<std::string> damaged;
};

//^============================================================================ one board's stream
struct BoardStream {
  int bd = -1, sn = -1;
  std::vector<InputFile> files;
  size_t cur = 0;
  SolReader * reader = nullptr;
  bool has = false;              /// reader->hit holds the next hit
  uint64_t doneBytes = 0;        /// bytes of the files already finished

  ~BoardStream(){ delete reader; }

  Hit * hit() const { return reader->hit; }
  uint64_t Pos() const { return doneBytes + (reader ? reader->GetFilePos() : 0); }

  /// Make the next hit current: the next block of this file, else the first of the next file.
  void Advance(Stats & st){
    has = false;
    while( cur < files.size() ){
      if( reader == nullptr ) reader = new SolReader(files[cur].path, 0);
      int rc = reader->ReadNextBlock();
      if( rc == 0 ){
        has = true;
        st.blocks++;
        return;
      }
      if( rc < -1 ){
        const char * what = rc == -2 ? "bad block header" : rc == -3 ? "trace/raw length beyond the buffer" : "last block cut off";
        char msg[512];
        snprintf(msg, sizeof msg, "%s: %s after %u blocks (byte %llu of %llu); the rest of the file is skipped",
                 files[cur].path.c_str(), what, reader->GetNumBlock(),
                 (unsigned long long) reader->GetFilePos(), (unsigned long long) files[cur].size);
        st.damaged.push_back(msg);
      }
      doneBytes += files[cur].size;
      delete reader;
      reader = nullptr;
      cur++;
    }
  }
};

//^============================================================================ options
struct Options {
  long long window = 100;
  int traceMode = MappedEvent::kNoTrace;
  int threads = 0;
  bool quiet = false;
  std::string out;
  std::vector<std::string> in;
};

/// --info: the build info of an output file, for `Solaris run` (is it up to date?)
static std::string Trimmed(std::string s){
  while( !s.empty() && (s.back() == '\n' || s.back() == ' ' || s.back() == '\r') ) s.pop_back();
  return s;
}
static int PrintInfo(const char * path){
  TFile f(path, "READ");
  if( f.IsZombie() ){ fprintf(stderr, "%s: cannot open\n", path); return 1; }
  TMacro * info = f.Get<TMacro>("info");
  if( info == nullptr ){ fprintf(stderr, "%s: no TMacro \"info\" (not a SolBuilder file)\n", path); return 1; }
  TIter next(info->GetListOfLines());
  while( TObject * o = next() ) printf("%s\n", o->GetName());
  std::string text;
  if( TMacro * m = f.Get<TMacro>("mapping") ){
    TIter nm(m->GetListOfLines());
    while( TObject * o = nm() ){ text += o->GetName(); text += "\n"; }
  }
  printf("mappingSame = %d\n", Trimmed(text) == Trimmed(kMappingText) ? 1 : 0);
  if( TMacro * ts = f.Get<TMacro>("timeStamp") ){             /// first, last [ns], runID
    TList * L = ts->GetListOfLines();
    if( L->GetSize() >= 2 ) printf("firstTs = %s\nlastTs = %s\n", L->At(0)->GetName(), L->At(1)->GetName());
  }
  return 0;
}

static void Usage(const char * prog){
  printf("%s [options] OUT.root FILE.sol...\n"
         "  -w, --window NS     event window from the event's first hit [ns] (default 100); < 0: one hit per event\n"
         "  -T, --trace MODE    none (default) | save | fit\n"
         "  -t, --threads N     fit threads (default: all cores; --trace fit only)\n"
         "  -q, --quiet         no progress line\n"
         "      --print-mapping print the compiled-in Mapping.h and exit\n"
         "      --info FILE.root    print FILE's build info and whether its Mapping.h is the compiled-in one\n", prog);
}

static int ParseOptions(int argc, char ** argv, Options & o){
  static struct option longOpts[] = {
    {"window", required_argument, nullptr, 'w'},
    {"trace", required_argument, nullptr, 'T'},
    {"threads", required_argument, nullptr, 't'},
    {"quiet", no_argument, nullptr, 'q'},
    {"print-mapping", no_argument, nullptr, 'M'},
    {"info", required_argument, nullptr, 'I'},
    {"help", no_argument, nullptr, 'h'},
    {nullptr, 0, nullptr, 0}};
  int c;
  while( (c = getopt_long(argc, argv, "w:T:t:qh", longOpts, nullptr)) != -1 ){
    char * end = nullptr;
    switch(c){
      case 'w': o.window = strtoll(optarg, &end, 10);
                if( *end ){ fprintf(stderr, "--window: not an integer: %s\n", optarg); return 1; } break;
      case 'T': { std::string m = optarg;
                  if( m == "none" ) o.traceMode = MappedEvent::kNoTrace;
                  else if( m == "save" ) o.traceMode = MappedEvent::kSave;
                  else if( m == "fit" ) o.traceMode = MappedEvent::kFit;
                  else { fprintf(stderr, "--trace: none, save or fit (not %s)\n", optarg); return 1; } } break;
      case 't': o.threads = (int) strtol(optarg, &end, 10);
                if( *end || o.threads < 1 ){ fprintf(stderr, "--threads: a positive integer\n"); return 1; } break;
      case 'q': o.quiet = true; break;
      case 'M': fputs(kMappingText, stdout); exit(0);
      case 'I': exit(PrintInfo(optarg));
      case 'h': Usage(argv[0]); exit(0);
      default: Usage(argv[0]); return 1;
    }
  }
  if( argc - optind < 2 ){ Usage(argv[0]); return 1; }
  o.out = argv[optind];
  for( int i = optind + 1; i < argc; i++ ) o.in.push_back(argv[i]);
  if( o.threads == 0 ) o.threads = std::max(1u, std::thread::hardware_concurrency());
  return 0;
}

//^============================================================================ fit a batch in parallel
static void FitBatch(std::vector<Event> & batch, size_t nEv, int nThreads, Stats & st){
  std::vector<GroupHit *> jobs;
  for( size_t e = 0; e < nEv; e++ )
    for( auto & g : batch[e].group )
      for( auto & h : g )
        if( !h.trace.empty() ) jobs.push_back(&h);
  if( jobs.empty() ) return;
  std::atomic<size_t> next(0);
  auto work = [&](){
    for( size_t j; (j = next.fetch_add(1)) < jobs.size(); ){
      GroupHit & h = *jobs[j];
      tracefit::Result r = tracefit::Fit(h.trace.data(), (int) h.trace.size());
      h.fitted = r.fitted;
      h.converged = r.converged;
      if( r.fitted ){ h.fitE = r.A; h.fitT = r.t0; h.fitRise = r.rise; h.fitChi2 = r.chi2; }
    }
  };
  int n = std::min<int>(nThreads, (int) jobs.size());
  std::vector<std::thread> pool;
  for( int i = 1; i < n; i++ ) pool.emplace_back(work);
  work();
  for( auto & th : pool ) th.join();
  for( const GroupHit * h : jobs ){
    if( !h->fitted ) st.fitFailed++;
    else { st.fitted++; if( !h->converged ) st.fitNotConverged++; }
  }
}

//^============================================================================ main
int main(int argc, char ** argv){
  Options opt;
  if( ParseOptions(argc, argv, opt) ) return 1;
  gsl_set_error_handler_off();
  const auto t0 = std::chrono::steady_clock::now();

  //--- Mapping.h
  MappingInfo mi;
  std::string merr = mi.Check();
  if( !merr.empty() ){
    fprintf(stderr, "\033[1;31mMapping.h (%s): %s\033[m\n", MAPPING_FILE, merr.c_str());
    return 1;
  }
  for( auto & w : mi.warnings ) printf("\033[1;33mMapping.h: %s\033[m\n", w.c_str());

  //--- input files, grouped by board
  std::vector<InputFile> files;
  for( auto & p : opt.in ){
    InputFile f;
    if( !ParseName(p, f) ){
      fprintf(stderr, "not a run file <exp>_<run>_<bd>_<sn>_<idx>.sol: %s\n", p.c_str());
      return 1;
    }
    struct stat sb;
    FILE * test = fopen(p.c_str(), "rb");
    if( test == nullptr || stat(p.c_str(), &sb) != 0 ){
      fprintf(stderr, "cannot read %s\n", p.c_str());
      if( test ) fclose(test);
      return 1;
    }
    fclose(test);
    f.size = (uint64_t) sb.st_size;
    files.push_back(f);
  }
  for( auto & f : files ){
    if( f.exp != files[0].exp || f.run != files[0].run ){
      fprintf(stderr, "the files are not one run: %s and %s\n", files[0].path.c_str(), f.path.c_str());
      return 1;
    }
  }
  std::sort(files.begin(), files.end(), [](const InputFile & a, const InputFile & b){
    return a.bd != b.bd ? a.bd < b.bd : a.idx < b.idx; });
  for( size_t i = 1; i < files.size(); i++ ){
    if( files[i].bd == files[i-1].bd && files[i].idx == files[i-1].idx ){
      fprintf(stderr, "board %d part %d given twice: %s, %s\n", files[i].bd, files[i].idx, files[i-1].path.c_str(), files[i].path.c_str());
      return 1;
    }
    if( files[i].bd == files[i-1].bd && files[i].sn != files[i-1].sn ){
      fprintf(stderr, "board %d has two serial numbers: %s, %s\n", files[i].bd, files[i-1].path.c_str(), files[i].path.c_str());
      return 1;
    }
  }
  std::vector<BoardStream> boards;
  uint64_t totBytes = 0;
  for( auto & f : files ){
    if( boards.empty() || boards.back().bd != f.bd ){
      boards.emplace_back();
      boards.back().bd = f.bd;
      boards.back().sn = f.sn;
    }
    boards.back().files.push_back(f);
    totBytes += f.size;
  }
  const int runID = files[0].run;

  printf("SolBuilder  %s run %d -> %s\n", files[0].exp.c_str(), runID, opt.out.c_str());
  printf("  mapping   %s\n", MAPPING_FILE);
  if( opt.window < 0 ) printf("  window    none (one hit per event)\n");
  else printf("  window    %lld ns from the first hit\n", opt.window);
  printf("  trace     %s%s\n", opt.traceMode == 0 ? "none" : opt.traceMode == 1 ? "save" : "fit",
         opt.traceMode == 2 ? (" (" + std::to_string(opt.threads) + " threads)").c_str() : "");
  for( auto & b : boards ){
    uint64_t s = 0;
    for( auto & f : b.files ) s += f.size;
    printf("  board %2d  sn %5d  %zu file(s)  %.1f MB\n", b.bd, b.sn, b.files.size(), s / 1048576.0);
    if( b.bd >= (int) mapping::map.size() )
      printf("\033[1;33m  board %d is not in Mapping.h: all its hits are unmapped\033[m\n", b.bd);
  }

  //--- output
  TFile * outFile = new TFile(opt.out.c_str(), "RECREATE");
  if( outFile == nullptr || outFile->IsZombie() ){
    fprintf(stderr, "cannot write %s\n", opt.out.c_str());
    return 1;
  }
  TTree * tree = new TTree("gen_tree", "SolBuilder");
  tree->SetDirectory(outFile);
  MappedEvent row;
  row.Book(tree, mi, opt.traceMode);

  //--- merge loop
  Stats st;
  for( auto & b : boards ){
    b.Advance(st);
    if( b.has && b.hit()->DPPType == DPPType::PSD ){
      fprintf(stderr, "\033[1;31m%s: PSD data; SolBuilder reads PHA only\033[m\n", b.files[b.cur].path.c_str());
      outFile->Close();
      unlink(opt.out.c_str());
      return 1;
    }
  }

  const bool wantTrace = opt.traceMode >= MappedEvent::kSave;
  const size_t kBatch = opt.traceMode == MappedEvent::kFit ? 4096 : 1;
  std::vector<Event> batch(kBatch);
  size_t nBatch = 0;
  std::vector<std::vector<uint64_t>> lastEvent(mi.nType);  /// [type][ID] -> the evID that last had this channel
  for( int k = 0; k < mi.nType; k++ ) lastEvent[k].assign(mapping::detMaxID[k] - mi.base[k], UINT64_MAX);

  auto flush = [&](){
    if( opt.traceMode == MappedEvent::kFit ) FitBatch(batch, nBatch, opt.threads, st);
    for( size_t i = 0; i < nBatch; i++ ) row.Fill(batch[i]);
    nBatch = 0;
  };

  uint64_t evID = 0, firstOfEvent = 0, prevTs = 0;
  bool open = false;
  int lastPct = -1;
  const bool tty = !opt.quiet && isatty(fileno(stdout));

  while( true ){
    int b = -1;
    uint64_t tmin = UINT64_MAX;
    for( int i = 0; i < (int) boards.size(); i++ ){
      if( boards[i].has && boards[i].hit()->timestamp <= tmin ){ tmin = boards[i].hit()->timestamp; b = i; }
    }
    if( b < 0 ) break;

    BoardStream & bs = boards[b];
    const Hit * h = bs.hit();
    if( h->DPPType == DPPType::PSD ){
      fprintf(stderr, "\033[1;31m%s: PSD block; SolBuilder reads PHA only\033[m\n", bs.files[bs.cur].path.c_str());
      outFile->Close();
      unlink(opt.out.c_str());
      return 1;
    }
    const uint64_t ts = h->timestamp;
    if( st.hits == 0 ) st.firstTs = ts;
    if( st.hits > 0 && ts < prevTs ) st.backward++;
    prevTs = ts;
    st.hits++;

    /// same rule as the DAQ EventBuilder: (ts - first) as unsigned, so an earlier hit starts a new event
    if( open && (opt.window < 0 || ts - firstOfEvent >= (uint64_t) opt.window) ){
      st.lastTs = firstOfEvent;
      if( ++nBatch == kBatch ) flush();
      open = false;
    }
    if( !open ){
      batch[nBatch].Reset(evID++, mi.nGroup);
      firstOfEvent = ts;
      open = true;
    }
    Event & ev = batch[nBatch];

    const int detID = MappingInfo::DetID(bs.bd, h->channel);
    const int type = detID < 0 ? -1 : mapping::FindDetTypeIndex(detID);
    if( type < 0 ){
      st.unmapped++;
      st.unmappedCh[{bs.bd, (int) h->channel}]++;
    }else{
      GroupHit gh;
      const int id = detID - mi.base[type];
      gh.id = (int16_t) id;
      gh.kd = (uint8_t) mi.kindOf[type];
      gh.e = (float) (h->energy * mapping::detParity[type]);
      gh.t = ts;
      const unsigned short f = h->dataType;
      if( f != DataFormat::Minimum ) gh.fineT = h->fine_timestamp;
      if( f == DataFormat::ALL || f == DataFormat::OneTrace || f == DataFormat::NoTrace )
        gh.flag = ((uint32_t) h->flags_high_priority << 16) | h->flags_low_priority;
      uint64_t & mark = lastEvent[type][id];
      if( mark == ev.evID ) st.repeats++;
      mark = ev.evID;

      if( wantTrace ){
        if( f != DataFormat::ALL && f != DataFormat::OneTrace ) st.noTrace++;
        else{
          size_t len = h->traceLenght;
          if( len > (size_t) MAX_TRACE_LEN ){ len = MAX_TRACE_LEN; st.traceCut++; }
          gh.trace.assign(h->analog_probes[0], h->analog_probes[0] + len);
          st.traces++;
        }
      }
      ev.group[mi.groupOf[type]].push_back(std::move(gh));
    }

    bs.Advance(st);

    if( !opt.quiet && (st.hits & 0xFFFF) == 0 ){
      uint64_t pos = 0;
      for( auto & x : boards ) pos += x.Pos();
      int pct = totBytes ? (int) (pos * 100 / totBytes) : 100;
      if( pct != lastPct ){
        lastPct = pct;
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        printf("  %3d%%  %llu events  %.1f s%s", pct, (unsigned long long) evID, el, tty ? "\r" : "\n");
        fflush(stdout);
      }
    }
  }
  if( open ){
    st.lastTs = firstOfEvent;
    nBatch++;
  }
  flush();
  st.events = evID;

  //--- write
  outFile->cd();
  tree->Write();

  TMacro timeStamp;
  timeStamp.AddLine(Form("%llu", (unsigned long long) st.firstTs));   /// first, last [ns], runID (as GeneralSort)
  timeStamp.AddLine(Form("%llu", (unsigned long long) st.lastTs));
  timeStamp.AddLine(Form("%d", runID));
  timeStamp.Write("timeStamp");

  TMacro mapText;
  mapText.SetTitle(MAPPING_FILE);
  {
    std::string s = kMappingText;
    size_t a = 0;
    while( a < s.size() ){
      size_t e = s.find('\n', a);
      if( e == std::string::npos ) e = s.size();
      mapText.AddLine(s.substr(a, e - a).c_str());
      a = e + 1;
    }
  }
  mapText.Write("mapping");

  const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  TMacro info;
  auto add = [&](const std::string & k, const std::string & v){ info.AddLine((k + " = " + v).c_str()); };
  add("program", "SolBuilder");
  add("git", SOLBUILDER_GIT);
  add("mapping", MAPPING_FILE);
  add("experiment", files[0].exp);
  add("runID", std::to_string(runID));
  add("windowNs", std::to_string(opt.window));
  add("trace", opt.traceMode == 0 ? "none" : opt.traceMode == 1 ? "save" : "fit");
  for( int g = 0; g < mi.nGroup; g++ ){
    if( !mi.active[g] ) continue;
    add("group", mi.prefix[g]);
    add(mi.prefix[g] + "Kinds", mi.KindNames(g));
    add(mi.prefix[g] + "NDet", std::to_string(mi.nDet[g]));
  }
  for( auto & f : files ) add("input", f.path + " (" + std::to_string(f.size) + " bytes)");
  add("blocks", std::to_string(st.blocks));
  add("hits", std::to_string(st.hits));
  add("events", std::to_string(st.events));
  add("repeats", std::to_string(st.repeats));
  add("unmappedHits", std::to_string(st.unmapped));
  for( auto & u : st.unmappedCh )   /// board channel count
    add("unmapped", std::to_string(u.first.first) + " " + std::to_string(u.first.second) + " " + std::to_string(u.second));
  add("backward", std::to_string(st.backward));
  if( wantTrace ){
    add("traces", std::to_string(st.traces));
    add("noTrace", std::to_string(st.noTrace));
  }
  if( opt.traceMode == MappedEvent::kFit ){
    add("fitted", std::to_string(st.fitted));
    add("fitFailed", std::to_string(st.fitFailed));
    add("fitNotConverged", std::to_string(st.fitNotConverged));
  }
  for( auto & d : st.damaged ) add("damaged", d);
  add("seconds", Form("%.2f", elapsed));
  info.Write("info");

  const double outMB = outFile->GetSize() / 1048576.0;
  outFile->Close();

  //--- summary
  printf("  %-60s\n", "100%");
  printf("  hits %llu -> events %llu in %.1f s; %s %.1f MB\n", (unsigned long long) st.hits,
         (unsigned long long) st.events, elapsed, opt.out.c_str(), outMB);
  printf("  time stamps %llu .. %llu ns (%.1f s)\n", (unsigned long long) st.firstTs, (unsigned long long) st.lastTs,
         (st.lastTs - st.firstTs) * 1e-9);
  if( st.unmapped ){
    printf("\033[1;33m  unmapped hits (dropped): %llu, on %zu channels (board-ch: hits)\033[m", (unsigned long long) st.unmapped, st.unmappedCh.size());
    int k = 0;
    for( auto & u : st.unmappedCh )
      printf("%s%3d-%-3d %9llu", (k++ % 4 == 0) ? "\n    " : "    ", u.first.first, u.first.second, (unsigned long long) u.second);
    printf("\n");
  }
  if( st.repeats ) printf("  repeated channel in one event: %llu (all kept)\n", (unsigned long long) st.repeats);
  if( st.backward ) printf("\033[1;33m  hits earlier than the previous hit (input not time-ordered): %llu\033[m\n", (unsigned long long) st.backward);
  if( wantTrace ){
    printf("  traces %llu", (unsigned long long) st.traces);
    if( st.noTrace ) printf(", %llu hits without a trace (data format without traces)", (unsigned long long) st.noTrace);
    printf("\n");
  }
  if( opt.traceMode == MappedEvent::kFit )
    printf("  fits %llu (not converged %llu), not fitted %llu\n", (unsigned long long) st.fitted,
           (unsigned long long) st.fitNotConverged, (unsigned long long) st.fitFailed);
  for( auto & d : st.damaged ) printf("\033[1;31m  DAMAGED %s\033[m\n", d.c_str());
  return st.damaged.empty() ? 0 : 2;
}
