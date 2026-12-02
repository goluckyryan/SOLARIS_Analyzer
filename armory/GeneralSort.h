#ifndef GeneralSort_h
#define GeneralSort_h

#include <TROOT.h>
#include <TChain.h>
#include <TTree.h>
#include <TFile.h>
#include <TSelector.h>
#include <TObjString.h>
#include <TGraph.h>
#include <TClonesArray.h>
#include <TF1.h>
#include <TStopwatch.h>
#include <TLeaf.h>

/// PROOF was removed from recent ROOT releases (e.g. 6.40 has no PROOF headers or libraries).
/// Without it the sort runs serially; parallel mode is refused at run time.
#if __has_include(<TProofOutputFile.h>)
  #include <TProofOutputFile.h>
  #define GENERALSORT_HAS_PROOF 1
#else
  #define GENERALSORT_HAS_PROOF 0
  class TProofOutputFile;
#endif

//^######################################### Skip list for trace fitting
//TODO

/*********************************=======

the sequence of each method 

1) Begin (master, stdout)
  2) SlaveBegin (slave)
    3) Init
    4) Notify
    5) Process (looping each event)
  6) SlaveTerminate
7) Terminate 

// variable in the Master will not pass to Slave

******************************************/

/// in Process_Sort, copy the Mapping.h to ~/.proof/working/
#include "../working/Mapping.h"

//^######################################### FIT FUNCTION
const int numPara = 6;
double fitFunc(double * x, double * par){   
  /// par[0] = A
  /// par[1] = t0
  /// par[2] = rise time
  /// par[3] = baseline
  /// par[4] = decay
  /// par[5] = pre-rise slope
  
  if( x[0] < par[1] ) return  par[3] + par[5] * (x[0]-par[1]);
  
  return par[3] + par[0] * (1 - TMath::Exp(- (x[0] - par[1]) / par[2]) ) * TMath::Exp(- (x[0] - par[1]) / par[4]);
}

TStopwatch stpWatch;

//^######################################### Class definition
// Header file for the classes stored in the TTree if any.
class GeneralSort : public TSelector {
public :
  TTree          *fChain;   //!pointer to the analyzed TTree or TChain

// Fixed size dimensions of array or collections stored in the TTree if any.

  /// Input buffer sizes. They MUST match the writer, SOLARIS_DAQ/Aux/EventBuilder.cpp:
  ///   MAX_MULTI     : the builder's maximum hits per event. Arrays here are filled up to `multi`,
  ///                   so a smaller size overflows on a big event.
  ///   MAX_TRACE_LEN : the builder's trace row length. ROOT fills `trace` with the READER's row
  ///                   stride, so any other value shifts every trace after the first onto the wrong
  ///                   hit, silently. Init() checks it against the file and disables traces if not.
  ///   MAX_TRACE_MULTI : rows allocated here for traces (the builder's 50000 x 5000 would be 1 GB).
  ///                   An event with more hits keeps its energies; only its traces are skipped.
  static const int MAX_MULTI       = 50000;
  static const int MAX_TRACE_LEN   = 5000;
  static const int MAX_TRACE_MULTI = 256;

  // Declaration of leaf types
  ULong64_t       evID;
  UInt_t          multi;
  UShort_t        bd[MAX_MULTI];   //[multi]
  UShort_t        ch[MAX_MULTI];   //[multi]
  UShort_t        e[MAX_MULTI];   //[multi]
  ULong64_t       e_t[MAX_MULTI];   //[multi]
  UShort_t        lowFlag[MAX_MULTI]; //[multi]
  UShort_t        highFlag[MAX_MULTI]; //[multi]
  Int_t           tl[MAX_MULTI];   //[multi]
  Int_t           trace[MAX_TRACE_MULTI][MAX_TRACE_LEN];   //[multi]

  /// bookkeeping of what had to be skipped, printed at the end
  Long64_t nEventTooBig;     /// multi > MAX_MULTI: event not written
  Long64_t nTraceSkipped;    /// multi > MAX_TRACE_MULTI: event written without traces
  Long64_t nHitBadBdCh;      /// board/channel outside the mapping
  Long64_t nHitBadDetID;     /// detID with no detector type, or slot >= detNum of its type
  int  Slot(int detID, int & detType); /// -1 if detID has no valid array slot
  void PrintSkipSummary();

  // List of branches
  TBranch        *b_evID;   //!
  TBranch        *b_multi;   //!
  TBranch        *b_bd;   //!
  TBranch        *b_ch;   //!
  TBranch        *b_e;   //!
  TBranch        *b_e_t;   //!
  TBranch        *b_lowFlag;   //!
  TBranch        *b_highFlag;   //!
  TBranch        *b_tl;   //!
  TBranch        *b_trace;   //!

  GeneralSort(TTree * /*tree*/ =0) : fChain(0) { 
    printf("constructor :: %s\n", __func__);

    isTraceExist = false;
    traceMethod = 0; // 0 = ignore trace, 1 = no trace fit, 2 = fit, 3 = trapezoid
  
    isParallel = false;

    saveFile = nullptr;
    newSaveTree = nullptr;

    eE = nullptr;
    eT = nullptr;

    arr = nullptr;
    gTrace = nullptr;
    gFit = nullptr;
    arrTrapezoid = nullptr;
    gTrapezoid = nullptr;

    teE = nullptr;
    teT = nullptr;
    teR = nullptr;

    nEventTooBig = 0;
    nTraceSkipped = 0;
    nHitBadBdCh = 0;
    nHitBadDetID = 0;
  }
  virtual ~GeneralSort() { }
  virtual Int_t   Version() const { return 2; }
  virtual void    Begin(TTree *tree);
  virtual void    SlaveBegin(TTree *tree);
  virtual void    Init(TTree *tree);
  virtual Bool_t  Notify();
  virtual Bool_t  Process(Long64_t entry);
  virtual Int_t   GetEntry(Long64_t entry, Int_t getall = 0) { return fChain ? fChain->GetTree()->GetEntry(entry, getall) : 0; }
  virtual void    SetOption(const char *option) { fOption = option; }
  virtual void    SetObject(TObject *obj) { fObject = obj; }
  virtual void    SetInputList(TList *input) { fInput = input; }
  virtual TList  *GetOutputList() const { return fOutput; }
  virtual void    SlaveTerminate();
  virtual void    Terminate();

  ClassDef(GeneralSort,0);

  bool isTraceExist;
  int traceMethod;

  void CleanUpMemory();

  void SetTraceMethod(int methodID) {traceMethod = methodID;}
  void PrintTraceMethod();

  void SetUpTree();
  void DecodeOption();
  bool isParallel;

  unsigned long NumEntries;

  TString saveFileName;
  TFile * saveFile; //!
  TProofOutputFile * proofFile; //!
  TTree * newSaveTree; //!

  Float_t   ** eE; //!
  ULong64_t ** eT; //!

  //trace
  TClonesArray * arr ;//!
  TGraph * gTrace; //!
  TF1 * gFit; //!
  TClonesArray * arrTrapezoid ;//!   
  TGraph * gTrapezoid; //!

  //trace energy, trigger time, rise time
  Float_t   **teE; //! 
  Float_t   **teT; //! 
  Float_t   **teR; //! 

};

#endif

#ifdef GeneralSort_cxx

//^##############################################################
void GeneralSort::SetUpTree(){

  printf("%s\n", __func__);

  if( isParallel){
#if GENERALSORT_HAS_PROOF
    proofFile = new TProofOutputFile(saveFileName, "M");
    saveFile = proofFile->OpenFile("RECREATE");
#endif
  }else{
    saveFile = new TFile(saveFileName,"RECREATE");
  }

  newSaveTree = new TTree("gen_tree", "Tree After GeneralSort");
  newSaveTree->SetDirectory(saveFile);
  newSaveTree->AutoSave();

  newSaveTree->Branch( "evID", &evID, "evID/l"); // simply copy

  eE = new Float_t * [mapping::nDetType];
  eT = new ULong64_t * [mapping::nDetType];

  for( int i = 0 ; i < mapping::nDetType; i++){
    if( mapping::detNum[i] == 0 ) continue;
    eE[i] = new Float_t[mapping::detNum[i]];
    eT[i] = new ULong64_t[mapping::detNum[i]];

    for( int j = 0; j < mapping::detNum[i]; j++){
      eE[i][j] =  TMath::QuietNaN();
      eT[i][j] = 0;
    }

    newSaveTree->Branch(  mapping::detTypeName[i].c_str(),        eE[i], Form("%s[%d]/F", mapping::detTypeName[i].c_str(), mapping::detNum[i]));
    newSaveTree->Branch( (mapping::detTypeName[i]+"_t").c_str(),  eT[i], Form("%s_t[%d]/l", mapping::detTypeName[i].c_str(), mapping::detNum[i]));
  }


  if( isTraceExist && traceMethod > 0){

    arr = new TClonesArray("TGraph");

    newSaveTree->Branch("trace", arr, 256000);
    arr->BypassStreamer();
    arr->Clear("C");

    if( traceMethod > 1 ){

      teE = new Float_t * [mapping::nDetType];
      teT = new Float_t * [mapping::nDetType];
      teR = new Float_t * [mapping::nDetType];

      for( int i = 0 ; i < mapping::nDetType; i++){
        if( mapping::detNum[i] == 0 ) continue;
        teE[i] = new Float_t[mapping::detNum[i]];
        teT[i] = new Float_t[mapping::detNum[i]];
        teR[i] = new Float_t[mapping::detNum[i]];

        for( int j = 0; j <mapping::detNum[i]; j++){
          teE[i][j] =  TMath::QuietNaN();
          teT[i][j] =  TMath::QuietNaN();
          teR[i][j] =  TMath::QuietNaN();
        }

        //TODO use a blackList to skip some trace

        newSaveTree->Branch( ("w" + mapping::detTypeName[i]).c_str(),      teE[i], Form("trace_%s[%d]/F",      mapping::detTypeName[i].c_str(), mapping::detNum[i]));
        newSaveTree->Branch( ("w" + mapping::detTypeName[i]+"T").c_str(),  teT[i], Form("trace_%s_time[%d]/F", mapping::detTypeName[i].c_str(), mapping::detNum[i]));
        newSaveTree->Branch( ("w" + mapping::detTypeName[i]+"R").c_str(),  teR[i], Form("trace_%s_rise[%d]/F", mapping::detTypeName[i].c_str(), mapping::detNum[i]));
      }

    }
  }
  
  if( !isParallel ) newSaveTree->Print("toponly");
}

//^##############################################################
void GeneralSort::DecodeOption(){
  TString option = GetOption();
  if( option != ""){
    TObjArray * tokens = option.Tokenize(",");
    traceMethod = ((TObjString*) tokens->At(0))->String().Atoi();
    saveFileName = ((TObjString*) tokens->At(1))->String();
    isParallel = ((TObjString*) tokens->At(2))->String().Atoi();
#if !GENERALSORT_HAS_PROOF
    if( isParallel ){
      printf("\033[1;31m !!! this ROOT has no PROOF: running serially\033[m\n");
      isParallel = false;
    }
#endif
  }else{
    traceMethod = -1;
    saveFileName = "temp.root";
    isParallel = false;
  }

  PrintTraceMethod();
  printf("    Parallel: %s \n", isParallel ? "Yes" : "No");
  printf("   save file: %s \n", saveFileName.Data());

}

//^##############################################################
void GeneralSort::Init(TTree *tree){
  printf("============= %s\n", __func__);
  // Set branch addresses and branch pointers
  if (!tree) return;
  fChain = tree;
  fChain->SetMakeClass(1);

  fChain->SetBranchAddress("evID",        &evID, &b_evID);
  fChain->SetBranchAddress("multi",      &multi, &b_multi);
  fChain->SetBranchAddress("bd",             bd, &b_bd);
  fChain->SetBranchAddress("ch",             ch, &b_ch);
  fChain->SetBranchAddress("e",               e, &b_e);
  fChain->SetBranchAddress("e_t",           e_t, &b_e_t);
  fChain->SetBranchAddress("lowFlag",   lowFlag, &b_lowFlag);
  fChain->SetBranchAddress("highFlag", highFlag, &b_highFlag);

  TBranch * br = (TBranch *) fChain->GetListOfBranches()->FindObject("traceLen");
  if( br == NULL ){
    printf(" ++++++++ no Trace.\n");
    isTraceExist = false;
  }else{
    printf(" ++++++++ Found Trace.\n");
    isTraceExist = true;

    /// The on-disk row length of trace[multi][N] must equal MAX_TRACE_LEN (see the class comment).
    TLeaf * traceLeaf = fChain->GetLeaf("trace");
    int fileTraceLen = traceLeaf ? traceLeaf->GetLenStatic() : -1;
    if( fileTraceLen != MAX_TRACE_LEN ){
      printf("\033[1;31m !!! trace row length in file = %d, GeneralSort expects %d. Traces DISABLED for this run.\033[m\n", fileTraceLen, MAX_TRACE_LEN);
      isTraceExist = false;
    }else{
      fChain->SetBranchAddress("traceLen", tl, &b_tl);
      fChain->SetBranchAddress("trace", trace, &b_trace);
    }
  }

  NumEntries = fChain->GetEntries();
  printf( " ======== total Entry : %ld\n", NumEntries);

  //########################### Get Option 
  DecodeOption();

  SetUpTree();

  gFit  = new TF1("gFit", fitFunc, 0, 1250, numPara);
  gFit->SetLineColor(6);

  printf("---- end of Init %s\n ", __func__);

}

Bool_t GeneralSort::Notify(){
  return kTRUE;
}

/// The detector's index in its type's array, or -1 when there is none. eE[detType] has
/// detNum[detType] entries, but the index is detID - (start of the type's ID block); the two
/// agree only while each type is numbered contiguously from its block start, so check it.
int GeneralSort::Slot(int detID, int & detType){
  detType = mapping::FindDetTypeIndex(detID);
  if( detType < 0 ) return -1;
  int slot = detID - (detType == 0 ? 0 : mapping::detMaxID[detType-1]);
  if( slot < 0 || slot >= mapping::detNum[detType] ) return -1;
  return slot;
}

void GeneralSort::PrintSkipSummary(){
  if( nEventTooBig + nTraceSkipped + nHitBadBdCh + nHitBadDetID == 0 ) return;
  printf("\033[1;31m ===== skipped while sorting:\033[m\n");
  if( nEventTooBig  ) printf("   events with multi > %d (not written)        : %lld\n", MAX_MULTI, nEventTooBig);
  if( nTraceSkipped ) printf("   events with multi > %d (written, no traces)   : %lld\n", MAX_TRACE_MULTI, nTraceSkipped);
  if( nHitBadBdCh   ) printf("   hits with board/channel outside the mapping : %lld\n", nHitBadBdCh);
  if( nHitBadDetID  ) printf("   hits whose detID has no array slot          : %lld\n", nHitBadDetID);
}

void GeneralSort::PrintTraceMethod(){
  const char* traceMethodStr;
  switch(traceMethod) {
    case  0 : traceMethodStr = "Ignore Trace"; break;
    case  1 : traceMethodStr = "None and Copy Trace"; break;
    case  2 : traceMethodStr = "Fit"; break;
    case  3 : traceMethodStr = "Trapezoid"; break;
    default:  traceMethodStr = "Unknown"; break;
  }
  printf("\033[1;33m ===== Trace method ? %s (%d) \033[m\n", traceMethodStr, traceMethod);
}

void GeneralSort::CleanUpMemory(){
  printf("Clean up memory");
  if( traceMethod > 1 ){
    for( int i = 0 ; i < mapping::nDetType; i++){
      if( mapping::detNum[i] == 0 ) continue;
      delete [] teE[i];
      delete [] teT[i];
      delete [] teR[i];

      delete [] eE[i];
      delete [] eT[i];
    }
    delete [] teE;
    delete [] teT;
    delete [] teR;
  }

  for( int i = 0 ; i < mapping::nDetType; i++){
    if( mapping::detNum[i] == 0 ) continue;
    delete [] eE[i];
    delete [] eT[i];
  }
  delete [] eE;
  delete [] eT;

  //trace
  if( arr ) delete arr ;
  if( gTrace ) delete gTrace; 
  if( gFit ) delete gFit;
  if( arrTrapezoid ) delete arrTrapezoid ;   
  if( gTrapezoid ) delete gTrapezoid;

  printf(".... done\n");

}

#endif // #ifdef GeneralSort_cxx
