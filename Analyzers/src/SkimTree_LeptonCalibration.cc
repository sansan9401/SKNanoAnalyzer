#include "SkimTree_LeptonCalibration.h"

void SkimTree_LeptonCalibration::processEvent(){
  if((!MCSample.Contains("Jpsi")&&!IsDATA)||DataStream.Contains(TRegexp("Muon[01]?"))||DataStream=="SingleMuon"){
    HSEvent ev=MakeHSEvent("mu");
    ev.SetLeptonPtCut(20,5);
    //EvalIDSF(ev);
    //EvalTriggerSF(ev);
    if(PassSelection(ev)){
      FillTree(ev);
    }
  }
  if(MCSample.Contains("Jpsi")||DataStream.Contains(TRegexp("Muon[01]?"))||DataStream=="SingleMuon"){
    HSEvent ev=MakeHSEvent("mu","Jpsi");
    ev.SetLeptonPtCut(20,0);
    //EvalIDSF(ev);
    //EvalTriggerSF(ev);
    if(PassSelection(ev)){
      for(int i=0,ni=ev.muons.size();i<ni;i++){
	for(int j=i+1,nj=ev.muons.size();j<nj;j++){
	  ev.lepton0=&ev.muons[i];
	  ev.lepton1=&ev.muons[j];
	  TLorentzVector dilepton=*ev.lepton0+*ev.lepton1;
	  if(dilepton.M()>2.7&&dilepton.M()<3.5)
	    FillTree(ev);
	}
      }
    }
  }
}
void SkimTree_LeptonCalibration::FillTree(HSEvent& ev){
  initializeVariables();
  t_event=EventNumber;
  t_event_run=RunNumber;
  t_event_lumi=luminosityBlock;
  t_event_era=GetEra();
  t_event_channel=ev.channel;
  t_event_hprefix=ev.hprefix;
  t_event_prefix=ev.prefix;
  t_event_suffix=ev.suffix;
  t_event_process_name=MCSample;
  if(IsDATA) t_event_process_name="data";
  if(IsDYSample&&ev.hprefix.Contains("tau_")) t_event_process_name="tau_"+MCSample;

  t_lepton0_px=ev.lepton0->Px();
  t_lepton0_py=ev.lepton0->Py();
  t_lepton0_pz=ev.lepton0->Pz();
  t_lepton0_e=ev.lepton0->E();
  t_lepton0_charge=ev.lepton0->Charge();
  t_lepton1_px=ev.lepton1->Px();
  t_lepton1_py=ev.lepton1->Py();
  t_lepton1_pz=ev.lepton1->Pz();
  t_lepton1_e=ev.lepton1->E();
  t_lepton1_charge=ev.lepton1->Charge();

  Gen matched_gen_l0_bare,matched_gen_l0_dressed,matched_gen_l0;
  Gen matched_gen_l1_bare,matched_gen_l1_dressed,matched_gen_l1;
  matched_gen_l0_bare=GetGenMatchedLepton(*ev.lepton0,gens);
  matched_gen_l1_bare=GetGenMatchedLepton(*ev.lepton1,gens);
  t_gen_lepton0_bare_px=matched_gen_l0_bare.Px();
  t_gen_lepton0_bare_py=matched_gen_l0_bare.Py();
  t_gen_lepton0_bare_pz=matched_gen_l0_bare.Pz();
  t_gen_lepton0_bare_e=matched_gen_l0_bare.E();
  t_gen_lepton0_dressed_px=matched_gen_l0_dressed.Px();
  t_gen_lepton0_dressed_py=matched_gen_l0_dressed.Py();
  t_gen_lepton0_dressed_pz=matched_gen_l0_dressed.Pz();
  t_gen_lepton0_dressed_e=matched_gen_l0_dressed.E();
  t_gen_lepton0_px=matched_gen_l0.Px();
  t_gen_lepton0_py=matched_gen_l0.Py();
  t_gen_lepton0_pz=matched_gen_l0.Pz();
  t_gen_lepton0_e=matched_gen_l0.E();
  t_gen_lepton0_charge=matched_gen_l0_bare.Charge();
  t_gen_lepton1_bare_px=matched_gen_l1_bare.Px();
  t_gen_lepton1_bare_py=matched_gen_l1_bare.Py();
  t_gen_lepton1_bare_pz=matched_gen_l1_bare.Pz();
  t_gen_lepton1_bare_e=matched_gen_l1_bare.E();
  t_gen_lepton1_dressed_px=matched_gen_l1_dressed.Px();
  t_gen_lepton1_dressed_py=matched_gen_l1_dressed.Py();
  t_gen_lepton1_dressed_pz=matched_gen_l1_dressed.Pz();
  t_gen_lepton1_dressed_e=matched_gen_l1_dressed.E();
  t_gen_lepton1_px=matched_gen_l1.Px();
  t_gen_lepton1_py=matched_gen_l1.Py();
  t_gen_lepton1_pz=matched_gen_l1.Pz();
  t_gen_lepton1_e=matched_gen_l1.E();
  t_gen_lepton1_charge=matched_gen_l1_bare.Charge();

  t_weight = ev.w.lumiweight*ev.w.PUweight*ev.w.prefireweight*ev.w.zptweight*ev.w.weakweight*ev.w.electronRECOSF*ev.w.electronIDSF*ev.w.muonTrackingSF*ev.w.muonRECOSF*ev.w.muonIDSF*ev.w.muonISOSF*ev.w.triggerSF;
  // t_weight_lumiweight = ev.w.lumiweight;
  // t_weight_PUweight = ev.w.PUweight;
  // t_weight_PUweight_up = ev.w.PUweight_up;
  // t_weight_PUweight_down = ev.w.PUweight_down;
  // t_weight_prefireweight = ev.w.prefireweight;
  // t_weight_prefireweight_up = ev.w.prefireweight_up;
  // t_weight_prefireweight_down = ev.w.prefireweight_down;
  // t_weight_z0weight = ev.w.z0weight;
  // t_weight_zptweight = ev.w.zptweight;
  // t_weight_zptweight_g = ev.w.zptweight_g;
  // t_weight_zptweight_gy = ev.w.zptweight_gy;
  // t_weight_zptweight_gym = ev.w.zptweight_gym;
  // t_weight_topptweight = ev.w.topptweight;
  // t_weight_weakweight = ev.w.weakweight;
  // t_weight_electronRECOSF = ev.w.electronRECOSF;
  // t_weight_electronIDSF = ev.w.electronIDSF;
  // t_weight_muonTrackingSF = ev.w.muonTrackingSF;
  // t_weight_muonRECOSF = ev.w.muonRECOSF;
  // t_weight_muonIDSF = ev.w.muonIDSF;
  // t_weight_muonISOSF = ev.w.muonISOSF;
  // t_weight_triggerSF = ev.w.triggerSF;
  // t_weight_triggerSF_up = ev.w.triggerSF_up;
  // t_weight_triggerSF_down = ev.w.triggerSF_down;
  // t_weight_triggerSF_mode1 = ev.w.triggerSF_mode1;
  // t_weight_triggerSF_interpolation = ev.w.triggerSF_interpolation;
  // t_weight_CFSF = ev.w.CFSF;
  // t_weight_CFSF_up = ev.w.CFSF_up;
  // t_weight_CFSF_down = ev.w.CFSF_down;
  // t_weight_fakeTF = ev.w.fakeTF;
  // t_weight_fakeTF_up = ev.w.fakeTF_up;
  // t_weight_fakeTF_down = ev.w.fakeTF_down;
  // t_weight_btagSF = ev.w.btagSF;
  // t_weight_btagSF_hup = ev.w.btagSF_hup;
  // t_weight_btagSF_hdown = ev.w.btagSF_hdown;
  // t_weight_btagSF_lup = ev.w.btagSF_lup;
  // t_weight_btagSF_ldown = ev.w.btagSF_ldown;
  // t_weight_btagSF_hcorr = ev.w.btagSF_hcorr;
  // t_weight_btagSF_huncorr = ev.w.btagSF_huncorr;
  // t_weight_btagSF_lcorr = ev.w.btagSF_lcorr;
  // t_weight_btagSF_luncorr = ev.w.btagSF_luncorr;
  // t_weight_bchargeSF = ev.w.bchargeSF;
  // t_weight_bchargeSF_s0m0 = ev.w.bchargeSF_s0m0;
  // t_weight_bchargeSF_s0m1 = ev.w.bchargeSF_s0m1;

  newtrees[ev.channel+ev.option]->Fill();

}

SkimTree_LeptonCalibration::SkimTree_LeptonCalibration(){}
SkimTree_LeptonCalibration::~SkimTree_LeptonCalibration(){}

void SkimTree_LeptonCalibration::WriteHist(){
  outfile->cd();
  for(auto& [key,newtree]:newtrees){
    newtree->Write();
  }
}

void SkimTree_LeptonCalibration::initializeAnalyzer(){
  HSAnalyzerCore::initializeAnalyzer();
  outfile->cd();
  newtrees["mu"]=MakeTree("mu");
  newtrees["muJpsi"]=MakeTree("muJpsi");
}
TTree* SkimTree_LeptonCalibration::MakeTree(TString treename){
  TTree* newtree=new TTree(treename,"Lepton Calibration");
  newtree->Branch("event", &t_event);
  newtree->Branch("event_run", &t_event_run);
  newtree->Branch("event_lumi", &t_event_lumi);
  newtree->Branch("event_era", &t_event_era);
  newtree->Branch("event_channel", &t_event_channel);
  newtree->Branch("event_hprefix", &t_event_hprefix);
  newtree->Branch("event_prefix", &t_event_prefix);
  newtree->Branch("event_suffix", &t_event_suffix);
  newtree->Branch("event_process_name", &t_event_process_name);
  newtree->Branch("lepton0_px", &t_lepton0_px);
  newtree->Branch("lepton0_py", &t_lepton0_py);
  newtree->Branch("lepton0_pz", &t_lepton0_pz);
  newtree->Branch("lepton0_e", &t_lepton0_e);
  newtree->Branch("lepton0_charge", &t_lepton0_charge);
  newtree->Branch("lepton1_px", &t_lepton1_px);
  newtree->Branch("lepton1_py", &t_lepton1_py);
  newtree->Branch("lepton1_pz", &t_lepton1_pz);
  newtree->Branch("lepton1_e", &t_lepton1_e);
  newtree->Branch("lepton1_charge", &t_lepton1_charge);
  newtree->Branch("gen_lepton0_bare_px", &t_gen_lepton0_bare_px);
  newtree->Branch("gen_lepton0_bare_py", &t_gen_lepton0_bare_py);
  newtree->Branch("gen_lepton0_bare_pz", &t_gen_lepton0_bare_pz);
  newtree->Branch("gen_lepton0_bare_e", &t_gen_lepton0_bare_e);
  newtree->Branch("gen_lepton0_dressed_px", &t_gen_lepton0_dressed_px);
  newtree->Branch("gen_lepton0_dressed_py", &t_gen_lepton0_dressed_py);
  newtree->Branch("gen_lepton0_dressed_pz", &t_gen_lepton0_dressed_pz);
  newtree->Branch("gen_lepton0_dressed_e", &t_gen_lepton0_dressed_e);
  newtree->Branch("gen_lepton0_px", &t_gen_lepton0_px);
  newtree->Branch("gen_lepton0_py", &t_gen_lepton0_py);
  newtree->Branch("gen_lepton0_pz", &t_gen_lepton0_pz);
  newtree->Branch("gen_lepton0_e", &t_gen_lepton0_e);
  newtree->Branch("gen_lepton0_charge", &t_gen_lepton0_charge);
  newtree->Branch("gen_lepton1_bare_px", &t_gen_lepton1_bare_px);
  newtree->Branch("gen_lepton1_bare_py", &t_gen_lepton1_bare_py);
  newtree->Branch("gen_lepton1_bare_pz", &t_gen_lepton1_bare_pz);
  newtree->Branch("gen_lepton1_bare_e", &t_gen_lepton1_bare_e);
  newtree->Branch("gen_lepton1_dressed_px", &t_gen_lepton1_dressed_px);
  newtree->Branch("gen_lepton1_dressed_py", &t_gen_lepton1_dressed_py);
  newtree->Branch("gen_lepton1_dressed_pz", &t_gen_lepton1_dressed_pz);
  newtree->Branch("gen_lepton1_dressed_e", &t_gen_lepton1_dressed_e);
  newtree->Branch("gen_lepton1_px", &t_gen_lepton1_px);
  newtree->Branch("gen_lepton1_py", &t_gen_lepton1_py);
  newtree->Branch("gen_lepton1_pz", &t_gen_lepton1_pz);
  newtree->Branch("gen_lepton1_e", &t_gen_lepton1_e);
  newtree->Branch("gen_lepton1_charge", &t_gen_lepton1_charge);
  newtree->Branch("weight", &t_weight);
  newtree->Branch("weight_lumiweight", &t_weight_lumiweight);
  newtree->Branch("weight_PUweight", &t_weight_PUweight);
  newtree->Branch("weight_PUweight_up", &t_weight_PUweight_up);
  newtree->Branch("weight_PUweight_down", &t_weight_PUweight_down);
  newtree->Branch("weight_prefireweight", &t_weight_prefireweight);
  newtree->Branch("weight_prefireweight_up", &t_weight_prefireweight_up);
  newtree->Branch("weight_prefireweight_down", &t_weight_prefireweight_down);
  newtree->Branch("weight_z0weight", &t_weight_z0weight);
  newtree->Branch("weight_zptweight", &t_weight_zptweight);
  newtree->Branch("weight_zptweight_g", &t_weight_zptweight_g);
  newtree->Branch("weight_zptweight_gy", &t_weight_zptweight_gy);
  newtree->Branch("weight_zptweight_gym", &t_weight_zptweight_gym);
  newtree->Branch("weight_topptweight", &t_weight_topptweight);
  newtree->Branch("weight_weakweight", &t_weight_weakweight);
  newtree->Branch("weight_electronRECOSF", &t_weight_electronRECOSF);
  newtree->Branch("weight_electronIDSF", &t_weight_electronIDSF);
  newtree->Branch("weight_muonTrackingSF", &t_weight_muonTrackingSF);
  newtree->Branch("weight_muonRECOSF", &t_weight_muonRECOSF);
  newtree->Branch("weight_muonIDSF", &t_weight_muonIDSF);
  newtree->Branch("weight_muonISOSF", &t_weight_muonISOSF);
  newtree->Branch("weight_triggerSF", &t_weight_triggerSF);
  newtree->Branch("weight_triggerSF_up", &t_weight_triggerSF_up);
  newtree->Branch("weight_triggerSF_down", &t_weight_triggerSF_down);
  newtree->Branch("weight_triggerSF_mode1", &t_weight_triggerSF_mode1);
  newtree->Branch("weight_triggerSF_interpolation", &t_weight_triggerSF_interpolation);
  newtree->Branch("weight_CFSF", &t_weight_CFSF);
  newtree->Branch("weight_CFSF_up", &t_weight_CFSF_up);
  newtree->Branch("weight_CFSF_down", &t_weight_CFSF_down);
  newtree->Branch("weight_fakeTF", &t_weight_fakeTF);
  newtree->Branch("weight_fakeTF_up", &t_weight_fakeTF_up);
  newtree->Branch("weight_fakeTF_down", &t_weight_fakeTF_down);
  newtree->Branch("weight_btagSF", &t_weight_btagSF);
  newtree->Branch("weight_btagSF_hup", &t_weight_btagSF_hup);
  newtree->Branch("weight_btagSF_hdown", &t_weight_btagSF_hdown);
  newtree->Branch("weight_btagSF_lup", &t_weight_btagSF_lup);
  newtree->Branch("weight_btagSF_ldown", &t_weight_btagSF_ldown);
  newtree->Branch("weight_btagSF_hcorr", &t_weight_btagSF_hcorr);
  newtree->Branch("weight_btagSF_huncorr", &t_weight_btagSF_huncorr);
  newtree->Branch("weight_btagSF_lcorr", &t_weight_btagSF_lcorr);
  newtree->Branch("weight_btagSF_luncorr", &t_weight_btagSF_luncorr);
  newtree->Branch("weight_bchargeSF", &t_weight_bchargeSF);
  newtree->Branch("weight_bchargeSF_s0m0", &t_weight_bchargeSF_s0m0);
  newtree->Branch("weight_bchargeSF_s0m1", &t_weight_bchargeSF_s0m1);  
  return newtree;
}
void SkimTree_LeptonCalibration::initializeVariables() {
  t_event = 0;
  t_event_run = 0;
  t_event_lumi = 0;
  t_event_era = "";
  t_event_channel = "";
  t_event_hprefix = "";
  t_event_prefix = "";
  t_event_suffix = "";
  t_event_process_name = "";

  t_lepton0_px = 0.0f;
  t_lepton0_py = 0.0f;
  t_lepton0_pz = 0.0f;
  t_lepton0_e = 0.0f;
  t_lepton0_charge = 0;
  t_lepton1_px = 0.0f;
  t_lepton1_py = 0.0f;
  t_lepton1_pz = 0.0f;
  t_lepton1_e = 0.0f;
  t_lepton1_charge = 0;

  t_gen_lepton0_bare_px = 0.0f;
  t_gen_lepton0_bare_py = 0.0f;
  t_gen_lepton0_bare_pz = 0.0f;
  t_gen_lepton0_bare_e = 0.0f;
  t_gen_lepton0_dressed_px = 0.0f;
  t_gen_lepton0_dressed_py = 0.0f;
  t_gen_lepton0_dressed_pz = 0.0f;
  t_gen_lepton0_dressed_e = 0.0f;
  t_gen_lepton0_px = 0.0f;
  t_gen_lepton0_py = 0.0f;
  t_gen_lepton0_pz = 0.0f;
  t_gen_lepton0_e = 0.0f;
  t_gen_lepton0_charge = 0;
  t_gen_lepton1_bare_px = 0.0f;
  t_gen_lepton1_bare_py = 0.0f;
  t_gen_lepton1_bare_pz = 0.0f;
  t_gen_lepton1_bare_e = 0.0f;
  t_gen_lepton1_dressed_px = 0.0f;
  t_gen_lepton1_dressed_py = 0.0f;
  t_gen_lepton1_dressed_pz = 0.0f;
  t_gen_lepton1_dressed_e = 0.0f;
  t_gen_lepton1_px = 0.0f;
  t_gen_lepton1_py = 0.0f;
  t_gen_lepton1_pz = 0.0f;
  t_gen_lepton1_e = 0.0f;
  t_gen_lepton1_charge = 0;

  t_weight = 1.0f;
  t_weight_lumiweight = 1.0f;
  t_weight_PUweight = 1.0f;
  t_weight_PUweight_up = 1.0f;
  t_weight_PUweight_down = 1.0f;
  t_weight_prefireweight = 1.0f;
  t_weight_prefireweight_up = 1.0f;
  t_weight_prefireweight_down = 1.0f;
  t_weight_z0weight = 1.0f;
  t_weight_zptweight = 1.0f;
  t_weight_zptweight_g = 1.0f;
  t_weight_zptweight_gy = 1.0f;
  t_weight_zptweight_gym = 1.0f;
  t_weight_topptweight = 1.0f;
  t_weight_weakweight = 1.0f;
  t_weight_electronRECOSF = 1.0f;
  t_weight_electronIDSF = 1.0f;
  t_weight_muonTrackingSF = 1.0f;
  t_weight_muonRECOSF = 1.0f;
  t_weight_muonIDSF = 1.0f;
  t_weight_muonISOSF = 1.0f;
  t_weight_triggerSF = 1.0f;
  t_weight_triggerSF_up = 1.0f;
  t_weight_triggerSF_down = 1.0f;
  t_weight_triggerSF_mode1 = 1.0f;
  t_weight_triggerSF_interpolation = 1.0f;
  t_weight_CFSF = 1.0f;
  t_weight_CFSF_up = 1.0f;
  t_weight_CFSF_down = 1.0f;
  t_weight_fakeTF = 1.0f;
  t_weight_fakeTF_up = 1.0f;
  t_weight_fakeTF_down = 1.0f;
  t_weight_btagSF = 1.0f;
  t_weight_btagSF_hup = 1.0f;
  t_weight_btagSF_hdown = 1.0f;
  t_weight_btagSF_lup = 1.0f;
  t_weight_btagSF_ldown = 1.0f;
  t_weight_btagSF_hcorr = 1.0f;
  t_weight_btagSF_huncorr = 1.0f;
  t_weight_btagSF_lcorr = 1.0f;
  t_weight_btagSF_luncorr = 1.0f;
  t_weight_bchargeSF = 1.0f;
  t_weight_bchargeSF_s0m0 = 1.0f;
  t_weight_bchargeSF_s0m1 = 1.0f;
}
