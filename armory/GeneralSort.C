#define GeneralSort_cxx

#include <iostream>
#include <fstream>
#include <string>

#include "GeneralSort.h"

#include <TH2.h>
#include <TStyle.h>
#include <TString.h>
#include <TSystem.h>
#include <TMath.h>

Long64_t processedEntry = 0;
float lastPercentage = 0;

//^##############################################################
Bool_t GeneralSort::Process(Long64_t entry){

  if( entry < 1 ) printf("============================== start processing data\n");

  ///initialization
  for( int i = 0; i < mapping::nDetType; i++){
    if( mapping::detNum[i] == 0 ) continue;
    for( int j = 0; j < mapping::detNum[i]; j++){
      eE[i][j] = TMath::QuietNaN();
      eT[i][j] = 0;

      if( isTraceExist && traceMethod > 1){
        teE[i][j] = TMath::QuietNaN();
        teT[i][j] = TMath::QuietNaN();
        teR[i][j] = TMath::QuietNaN();
      }
    }
  }

  b_evID->GetEntry(entry);
  b_multi->GetEntry(entry);

  /// multi comes straight off disk; check it BEFORE reading the [multi] arrays into fixed buffers.
  if( multi > (UInt_t) MAX_MULTI ){
    if( nEventTooBig < 10 ) printf("\033[1;31m !!! evID %llu: multi = %u > %d, event skipped\033[m\n", evID, multi, MAX_MULTI);
    nEventTooBig ++;
    return kTRUE;
  }

  b_bd->GetEntry(entry);
  b_ch->GetEntry(entry);
  b_e->GetEntry(entry);
  b_e_t->GetEntry(entry);

  /// per hit: array slot, or -1 when the hit has none (unmapped, or outside the arrays)
  std::vector<int> hitType(multi, -1), hitSlot(multi, -1), hitDetID(multi, -1);

  for( unsigned int i = 0 ; i < multi; i++){

    if( bd[i] >= mapping::map.size() || ch[i] >= mapping::map[bd[i]].size() ){
      if( nHitBadBdCh < 10 ) printf("\033[1;31m !!! evID %llu: board %u channel %u is outside the mapping, hit skipped\033[m\n", evID, bd[i], ch[i]);
      nHitBadBdCh ++;
      continue;
    }
    int detID = mapping::map[bd[i]][ch[i]];
    if( detID < 0 ) continue;

    int detType;
    int slot = Slot(detID, detType);
    if( slot < 0 ){
      if( nHitBadDetID < 10 ) printf("\033[1;31m !!! detID %d (board %u ch %u) has no array slot (type %d), hit skipped\033[m\n", detID, bd[i], ch[i], detType);
      nHitBadDetID ++;
      continue;
    }

    hitType[i] = detType;
    hitSlot[i] = slot;
    hitDetID[i] = detID;
    eE[detType][slot] = e[i] * mapping::detParity[detType];
    eT[detType][slot] = e_t[i];
  }

  //@===================================== Trace
  if(  isTraceExist && traceMethod > 0 ){

    arr->Clear("C"); /// before the skip below, or a skipped event would carry the previous event's traces

    if( multi > (UInt_t) MAX_TRACE_MULTI ){
      nTraceSkipped ++;    /// too many rows for the trace buffer: keep energies, skip traces
    }else{

    b_tl->GetEntry(entry);
    b_trace->GetEntry(entry);

    int countTrace = 0;

    arr->Clear("C");

    for( unsigned int i = 0; i < multi; i++){
      if( hitSlot[i] < 0 ) continue;
      int detID = hitDetID[i];

      /// the builder stores the digitizer's trace length but copies at most MAX_TRACE_LEN samples
      int traceLength = TMath::Min(tl[i], MAX_TRACE_LEN);
      gTrace = (TGraph*) arr->ConstructedAt(countTrace, "C");
      gTrace->Clear();         
      gTrace->Set(traceLength);         
         
      gTrace->SetTitle(Form("ev:%llu,nHit:%d,id:%d,len:%d", evID, i, detID, traceLength));
      countTrace ++;

      for( int k = 0 ; k < traceLength; k++){
        gTrace->SetPoint(k, k, trace[i][k]);
      }

      //***=================== fit
      if( traceMethod == 2){

        int detType = hitType[i];

        //TODO use a blackList
        //if( mapping::detTypeName[detType] != "rdt") continue;

        gFit->SetRange(0, traceLength);

        gFit->SetParameter(0, e[i]);
        gFit->SetParameter(1, 100);   //triggerTime //TODO how to not hardcode?
        gFit->SetParameter(2, 10);    //rise time   //TODO how to not hardcode?
        gFit->SetParameter(3, trace[i][0]);  //base line 
        gFit->SetParameter(4, 100);   // decay  //TODO how to not hardcode?
        gFit->SetParameter(5, -0.01); // pre-rise slope //TODO how to not hardcode?

        gFit->SetParLimits(1, 85, 125); //raneg for the trigger time
        gFit->SetParLimits(5, -2, 0);

        gTrace->Fit("gFit", "QR", "", 0, traceLength);

        int slot = hitSlot[i];
        teE[detType][slot] = gFit->GetParameter(0);
        teT[detType][slot] = gFit->GetParameter(1);
        teR[detType][slot] = gFit->GetParameter(2);

        // delete gFit;
        // gFit = nullptr;
      }

      //***=================== Trapezoid filter
      if( traceMethod == 3){
        //TODO
      }

    }

    } // multi <= MAX_TRACE_MULTI
  }

  if( !isParallel){
    processedEntry ++;
    float percentage = processedEntry*100.0/NumEntries;
    if( percentage >= lastPercentage ) {
      TString msg; msg.Form("%lu", NumEntries);
      int len = msg.Sizeof();
      double elapsed = stpWatch.RealTime();
      double expect  = percentage > 0 ? elapsed/percentage*100 : 0;
      printf("Processed : %*lld, %3.0f%% | Elapsed %6.1f sec | expect %6.1f sec\n\033[A\r", len, entry, percentage, elapsed, expect);
      stpWatch.Start(kFALSE);
      lastPercentage = percentage + 1.0;
      if( lastPercentage >= 100)  printf("\n");

    }
  }

  newSaveTree->Fill();

  return kTRUE;
}

//^##############################################################
void GeneralSort::Terminate(){

  printf("=============================== %s\n", __func__);

  // CleanUpMemory(); //? Should Clean?

  if( !isParallel){
    stpWatch.Start(kFALSE);
    saveFile->cd();
    // newSaveTree->Print("toponly");
    newSaveTree->Write();
    saveFile->Close();
  }

  //get entries
  saveFile = TFile::Open(saveFileName);
  if( saveFile->IsOpen() ){
    TTree * tree = (TTree*) saveFile->FindObjectAny("gen_tree");
    int validCount = tree->GetEntries();  
    saveFile->Close();
    printf("=========================================================================\n");
    PrintTraceMethod();
    printf("----- saved as \033[1;33m%s\033[0m. valid event: %d\n", saveFileName.Data() , validCount);
    printf("=========================================================================\n");
  }
  if( !isParallel ) PrintSkipSummary();
}

//^##############################################################
void GeneralSort::Begin(TTree * tree){

  printf( "================================================================================\n");
  printf( "============================   SOLARIS GeneralSort.C   =========================\n");
  printf( "================================================================================\n");

  mapping::PrintMapping();

  DecodeOption();
  if(!isParallel) {
    tree->GetEntriesFast();
    stpWatch.Start();
  }

}

void GeneralSort::SlaveBegin(TTree * /*tree*/){
}

void GeneralSort::SlaveTerminate(){  
  printf("============= %s\n", __func__);
  if( isParallel){
    printf("%s::SaveTree\n", __func__);
    saveFile->cd();
    newSaveTree->Write();
#if GENERALSORT_HAS_PROOF
    fOutput->Add(proofFile);
#endif
    saveFile->Close();
    PrintSkipSummary(); /// per worker: the counters live on each worker
    printf("---- closing this worker\n");
  }
}