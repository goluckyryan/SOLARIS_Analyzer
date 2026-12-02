
#include "TTree.h"
#include "TChain.h"
#include "TMacro.h"
#include "TFile.h"

/// PROOF was removed from recent ROOT releases (e.g. 6.40). Without it, nWorker > 1 runs serially.
#if __has_include("TProof.h")
  #include "TProof.h"
  #define GENERALSORTAGENT_HAS_PROOF 1
#else
  #define GENERALSORTAGENT_HAS_PROOF 0
#endif

void GeneralSortAgent(Int_t runNum, int nWorker = 1, int traceMethod = 0){

  TString name;
  name.Form("../root_data/run%03d.root", runNum);

  TChain * chain = new TChain("tree");
  chain->Add(name);

  chain->GetListOfFiles()->Print();

  printf("\033[1;33m---------------------total number of Events %llu\033[0m\n", chain->GetEntries());

  if( chain->GetEntries() == 0 ) return;

  //this is the option for TSelector, the first one is traceMethod, 2nd is save fileName;
  TString option;

#if !GENERALSORTAGENT_HAS_PROOF
  if( abs(nWorker) != 1 ){
    printf("\033[1;31m !!! this ROOT has no PROOF: nWorker = %d ignored, sorting serially\033[m\n", nWorker);
    nWorker = 1;
  }
#endif

  if( abs(nWorker) == 1){

    option.Form("%d,../root_data/gen_run%03d.root,%d", traceMethod, runNum, 0);
    chain->Process("../armory/GeneralSort.C+", option);

  }else{
#if GENERALSORTAGENT_HAS_PROOF
    TProof * p = TProof::Open("", Form("workers=%d", abs(nWorker)));
    p->ShowCache();
    printf("----------------------------\n");

    chain->SetProof();
    option.Form("%d,../root_data/gen_run%03d.root,%d", traceMethod, runNum, 1);
    chain->Process("../armory/GeneralSort.C+", option);
#endif
  }

  //========== open the output root and copy teh timestamp Marco

  TFile * f1 = new TFile(Form("../root_data/run%03d.root", runNum), "READ");
  TMacro * m = (TMacro* ) f1->Get("timeStamp");
  if( m == nullptr ){
    printf("\033[1;31m !!! no timeStamp macro in run%03d.root; gen_run%03d.root gets none\033[m\n", runNum, runNum);
    f1->Close();
    delete f1;
    delete chain;
    return;
  }
  m->AddLine(Form("%d", runNum));

  TFile * f2 = new TFile(Form("../root_data/gen_run%03d.root", runNum), "UPDATE");
  f2->cd();
  m->Write("timeStamp");

  f1->Close();
  f2->Close();
  delete f1;
  delete f2;

  delete chain;

}
