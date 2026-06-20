
#include "HSAnalyzerCore.h"

HSAnalyzerCore::HSAnalyzerCore(){}
HSAnalyzerCore::~HSAnalyzerCore(){
  DeleteEfficiency();
  DeleteZptWeight();
}

void HSAnalyzerCore::initializeAnalyzer(){
  AnalyzerCore::initializeAnalyzer();
  if(MaxEvent>0) reductionweight=1.*fChain->GetEntries()/MaxEvent;
  else reductionweight=1.;
  IsDYSample=false;
  IsTTSample=false;
  IsTTLLSample=false;
  if(MCSample.Contains("DYJets")||MCSample.Contains("ZToEE")||MCSample.Contains("ZToMuMu")||MCSample.Contains(TRegexp("DY[0-9]Jets"))) IsDYSample=true;
  if(MCSample.Contains(TRegexp("TT[LJ][LJ]"))) IsTTSample=true;
  if(MCSample.Contains("TTLL")) IsTTLLSample=true;
  SetupEfficiency();
  SetupZptWeight();
  SetupRoccoR();
}

void HSAnalyzerCore::executeEvent(){
  beginEvent();
  processEvent();
}
void HSAnalyzerCore::beginEvent(){
  _event=GetEvent();
  if(!IsDATA){
    lhes=GetAllLHEs();
    gens=GetAllGens();
    if(IsDYSample||MCSample.Contains("GamGamToLL")||IsTTLLSample){
      GetAFBLHEParticles(lhes,lhe_p0,lhe_p1,lhe_l0,lhe_l1,lhe_j0);
      GetAFBGenParticles(gens,gen_p0,gen_p1,gen_l0,gen_l1,3);
      GetAFBGenParticles(gens,gen_p0,gen_p1,gen_l0_dressed,gen_l1_dressed,1);
      GetAFBGenParticles(gens,gen_p0,gen_p1,gen_l0_bare,gen_l1_bare,0);
    }
  }
}
void HSAnalyzerCore::processEvent(){
  //testGenJpsi();
  HSEvent ev=MakeHSEvent("mu");
  processHSEvent(ev);
}
void HSAnalyzerCore::testGenJpsi(){
  auto IsDescendant=[&](Gen ancestor,Gen descendant){
    Gen current=descendant;
    while(current.Index()>=ancestor.Index()){
      if(current.Index()==ancestor.Index())
	return true;
      if(current.MotherIndex()<0) return false;
      current=gens[current.MotherIndex()];
    }
    return false;
  };
  RVec<Gen> muons;
  for(auto& gen:gens){
    if(abs(gen.PID())==13){
      muons.push_back(gen);
    }
  }
  Gen jpsi,mm_preFSR,mp_preFSR,mm_postFSR,mp_postFSR;
  for(int i=0,n=muons.size();i<n;i++){
    for(int j=i+1;j<n;j++){
      if(muons[i].MotherIndex()!=muons[j].MotherIndex()) continue;
      if(muons[i].MotherIndex()<0||muons[i].MotherIndex()>=gens.size()) continue;
      if(gens[muons[i].MotherIndex()].PID()!=443) continue;
      if(muons[i].PID()==13){
	jpsi=gens[muons[i].MotherIndex()];
	mm_preFSR=muons[i];
	mm_postFSR=muons[i];
	mp_preFSR=muons[j];
	mp_postFSR=muons[j];
      }
    }
  }
  if(mm_postFSR.Status()!=1){
    for(auto muon:muons){
      if(muon.Status()!=1) continue;
      if(!IsDescendant(mm_preFSR,muon)) continue;
      mm_postFSR=muon;
      break;
    }
  }
  if(mp_postFSR.Status()!=1){
    for(auto muon:muons){
      if(muon.Status()!=1) continue;
      if(!IsDescendant(mp_preFSR,muon)) continue;
      mp_postFSR=muon;
      break;
    }
  }
  HSEvent ev=MakeHSEvent("mu","Jpsi");
  ev.SetLeptonPtCut(24,5);
  Muon mm_reco,mp_reco;
  for(auto& muon:GetAllMuons()){
    Gen match=GetGenMatchedLepton(muon,gens);
    if(match.Index()==mm_postFSR.Index()){
      mm_reco=muon;
    }else if(match.Index()==mp_postFSR.Index()){
      mp_reco=muon;
    }
  }
  double weight=ev.w.lumiweight;
  FillHist("jpsi",jpsi.M(),weight,300,2.8,3.4);
  FillHist("dimuon_pre",(mm_preFSR+mp_preFSR).M(),weight,300,2.8,3.4);
  FillHist("dimuon_post",(mm_postFSR+mp_postFSR).M(),weight,300,2.8,3.4);
  FillHist("deltaR_post",mm_postFSR.DeltaR(mp_postFSR),weight,100,0,1);
  FillHist("dimuon_pt_post",(mm_postFSR+mp_postFSR).Pt(),weight,100,0,100);
  FillHist("muon_pt_post",mm_postFSR.Pt(),weight,100,0,100);
  if(mm_reco.Pt()>0.1&&mp_reco.Pt()>0.1){
    FillHist("dimuon_reco",(mm_reco+mp_reco).M(),weight,300,2.8,3.4);
    FillHist("deltaR_reco",mm_reco.DeltaR(mp_reco),weight,100,0,1);
    FillHist("dimuon_pt_reco",(mm_reco+mp_reco).Pt(),weight,100,0,100);
    FillHist("muon_pt_reco",mm_reco.Pt(),weight,100,0,100);
  }

  if(mp_postFSR.Pt()>5&&mm_postFSR.Pt()>5){
    FillHist("gencut_jpsi",jpsi.M(),weight,300,2.8,3.4);
    FillHist("gencut_dimuon_pre",(mm_preFSR+mp_preFSR).M(),weight,300,2.8,3.4);
    FillHist("gencut_dimuon_post",(mm_postFSR+mp_postFSR).M(),weight,300,2.8,3.4);
    FillHist("gencut_deltaR_post",mm_postFSR.DeltaR(mp_postFSR),weight,100,0,1);
    FillHist("gencut_dimuon_pt_post",(mm_postFSR+mp_postFSR).Pt(),weight,100,0,100);
    FillHist("gencut_muon_pt_post",mm_postFSR.Pt(),weight,100,0,100);
    if(mm_reco.Pt()>0.1&&mp_reco.Pt()>0.1){
      FillHist("gencut_dimuon_reco",(mm_reco+mp_reco).M(),weight,300,2.8,3.4);
      FillHist("gencut_deltaR_reco",mm_reco.DeltaR(mp_reco),weight,100,0,1);
      FillHist("gencut_dimuon_pt_reco",(mm_reco+mp_reco).Pt(),weight,100,0,100);
      FillHist("gencut_muon_pt_reco",mm_reco.Pt(),weight,100,0,100);
    }
  }

  
  if(PassSelection(ev)){
    FillHist("cut_jpsi",jpsi.M(),weight,300,2.8,3.4);
    FillHist("cut_dimuon_pre",(mm_preFSR+mp_preFSR).M(),weight,300,2.8,3.4);
    FillHist("cut_dimuon_post",(mm_postFSR+mp_postFSR).M(),weight,300,2.8,3.4);
    FillHist("cut_deltaR_post",mm_postFSR.DeltaR(mp_postFSR),weight,100,0,1);
    FillHist("cut_dimuon_pt_post",(mm_postFSR+mp_postFSR).Pt(),weight,100,0,100);
    FillHist("cut_muon_pt_post",mm_postFSR.Pt(),weight,100,0,100);
    if(mm_reco.Pt()>0.1&&mp_reco.Pt()>0.1){
      FillHist("cut_dimuon_reco",(mm_reco+mp_reco).M(),weight,300,2.8,3.4);
      FillHist("cut_deltaR_reco",mm_reco.DeltaR(mp_reco),weight,100,0,1);
      FillHist("cut_dimuon_pt_reco",(mm_reco+mp_reco).Pt(),weight,100,0,100);
      FillHist("cut_muon_pt_reco",mm_reco.Pt(),weight,100,0,100);
    }
  }  
  // cout<<setprecision(6);
  // cout<<"jpsi: "<<jpsi.M()<<endl;
  // cout<<"dimuon pre: "<<(mm_preFSR+mp_preFSR).M()<<endl;
  // cout<<"dimuon post: "<<(mm_postFSR+mp_postFSR).M()<<endl;
}
void HSAnalyzerCore::testTemp(){
  {
  HSEvent ev=MakeHSEvent("mu");
  processHSEvent(ev);
  }
  {
  HSEvent ev=MakeHSEvent("mu","jpsi");
  ev.prefix="jpsi/"+ev.prefix;
  EvalIDSF(ev);
  EvalTriggerSF(ev);
  if(!PassSelection(ev)) return;

  for(int i=0,ni=ev.muons.size();i<ni;i++){
    for(int j=i+1,nj=ev.muons.size();j<nj;j++){
      Lepton *lepton0=&ev.muons[i];
      Lepton *lepton1=&ev.muons[j];
      TLorentzVector dilepton=*lepton0+*lepton1;
      if(dilepton.M()<2.8||dilepton.M()>3.4) continue;
      double weight=ev.w.lumiweight*ev.w.muonIDSF*ev.w.triggerSF;
      FillHist(ev.prefix+ev.hprefix+"mass",dilepton.M(),weight,300,2.8,3.4);
      FillHist(ev.prefix+ev.hprefix+"l0pt",lepton0->Pt(),weight,100,0,50);
      FillHist(ev.prefix+ev.hprefix+"l1pt",lepton1->Pt(),weight,100,0,50);
      FillHist(ev.prefix+ev.hprefix+"lpt",lepton0->Pt(),weight,100,0,50);
      FillHist(ev.prefix+ev.hprefix+"lpt",lepton1->Pt(),weight,100,0,50);
      
      weight=ev.w.lumiweight;
      TString suffix="_nosf";
      FillHist(ev.prefix+ev.hprefix+"mass"+suffix,dilepton.M(),weight,300,2.8,3.4);
      FillHist(ev.prefix+ev.hprefix+"l0pt"+suffix,lepton0->Pt(),weight,100,0,50);
      FillHist(ev.prefix+ev.hprefix+"l1pt"+suffix,lepton1->Pt(),weight,100,0,50);
      FillHist(ev.prefix+ev.hprefix+"lpt"+suffix,lepton0->Pt(),weight,100,0,50);
      FillHist(ev.prefix+ev.hprefix+"lpt"+suffix,lepton1->Pt(),weight,100,0,50);
    }
  }
  }
}
void HSAnalyzerCore::processHSEvent(HSEvent& ev){
  EvalIDSF(ev);
  EvalTriggerSF(ev);

  //EvalDefaultWeight(ev);
  ev.default_weight=ev.w.lumiweight*ev.w.muonIDSF*ev.w.triggerSF*ev.w.zptweight;
  ev.weight=ev.default_weight;
  Variations v=MakeVariations(ev);

  for(auto& [vsuf,variation]:v){
    Apply(ev,vsuf,variation);
    if(PassSelection(ev,vsuf=="")){
      FillHists(ev);
    }
  }
}
Variations HSAnalyzerCore::MakeVariations(const HSEvent& ev){
  Variations v;
  AddVariationWeight(v,"",ev.default_weight);
  if(!IsDATA){
    if(IsDYSample){
      AddVariationWeight(v,"_zptg",ev.default_weight/ev.w.zptweight*ev.w.zptweight_g);
      AddVariationWeight(v,"_zptgy",ev.default_weight/ev.w.zptweight*ev.w.zptweight_gy);
      AddVariationWeight(v,"_zptgym",ev.default_weight/ev.w.zptweight*ev.w.zptweight_gym);
      AddVariationWeight(v,"_nozptweight",ev.default_weight/ev.w.zptweight);
    }
    AddVariationWeight(v,"_noefficiencySF",ev.default_weight/ev.w.muonIDSF/ev.w.triggerSF);
  }
  const vector<double> nmem={1,0,1,1,1,1,1,1};
  for(int i=0,ni=nmem.size();i<ni;i++){
    for(int j=0,nj=nmem[i];j<nj;j++){
      AddVariationMuonMomentum(v,Form("_muonmomentum_s%dm%d",i,j),i,j);
    }
  }
  AddVariationMuonMomentum(v,"_nomuonmomentum",-1,0);
  return v;
}
void HSAnalyzerCore::Apply(HSEvent& ev,TString vsuf,unique_ptr<Variation>& v){
  ev.vsuffix=vsuf;

  if(typeid(*v)==typeid(VariationWeight)){
    const VariationWeight* vv=static_cast<const VariationWeight*>(&(*v));
    ev.weight=vv->weight;
  }else{
    ev.weight=ev.default_weight;
  }

  if(typeid(*v)==typeid(VariationMuonMomentum)){
    const VariationMuonMomentum* vv=static_cast<const VariationMuonMomentum*>(&(*v));
    if(ev.muonmomentum_set!=vv->set||ev.muonmomentum_mem!=vv->mem){
      ev.muons=MuonMomentumCorrection(ev.muons,vv->set,vv->mem,false);
      ev.amuons=MuonMomentumCorrection(ev.amuons,vv->set,vv->mem,false);
      ev.SetLeptons();
      ev.muonmomentum_set=vv->set;
      ev.muonmomentum_mem=vv->mem;
    }
  }else{
    if(ev.muonmomentum_set!=ev.default_muonmomentum_set||ev.muonmomentum_mem!=ev.default_muonmomentum_mem){
      ev.muons=MuonMomentumCorrection(ev.muons,ev.default_muonmomentum_set,ev.default_muonmomentum_mem,false);
      ev.amuons=MuonMomentumCorrection(ev.amuons,ev.default_muonmomentum_set,ev.default_muonmomentum_mem,false);
      ev.SetLeptons();
      ev.muonmomentum_set=ev.default_muonmomentum_set;
      ev.muonmomentum_mem=ev.default_muonmomentum_mem;
    }
  }

  // if(typeid(*v)==typeid(VariationElectronEnergy)){
  //   const VariationElectronEnergy* vv=static_cast<const VariationElectronEnergy*>(&(*v));
  //   if(ev.electronenergy_set!=vv->set||ev.electronenergy_mem!=vv->mem){
  //     ev.electrons=ElectronEnergyCorrection(ev.electrons,vv->set,vv->mem,false);
  //     ev.aelectrons=ElectronEnergyCorrection(ev.aelectrons,vv->set,vv->mem,false);
  //     ev.SetLeptons();
  //     ev.electronenergy_set=vv->set;
  //     ev.electronenergy_mem=vv->mem;
  //   }
  // }else{
  //   if(ev.electronenergy_set!=ev.default_electronenergy_set||ev.electronenergy_mem!=ev.default_electronenergy_mem){
  //     ev.electrons=ElectronEnergyCorrection(ev.electrons,ev.default_electronenergy_set,ev.default_electronenergy_mem,false);
  //     ev.aelectrons=ElectronEnergyCorrection(ev.aelectrons,ev.default_electronenergy_set,ev.default_electronenergy_mem,false);
  //     ev.SetLeptons();
  //     ev.electronenergy_set=ev.default_electronenergy_set;
  //     ev.electronenergy_mem=ev.default_electronenergy_mem;
  //   }
  // }

  // if(typeid(*v)==typeid(VariationJES)){
  //   const VariationJES* vv=static_cast<const VariationJES*>(&(*v));
  //   if(ev.JES_direction!=vv->direction){
  //     ev.jets=ScaleJets(ev.jets,vv->direction);
  //     ev.bjets=ScaleJets(ev.bjets,vv->direction);
  //     ev.JES_direction=vv->direction;
  //   }
  // }else{
  //   if(ev.JES_direction!=ev.default_JES_direction){
  //     ev.jets=ScaleJets(ev.jets,ev.default_JES_direction);
  //     ev.bjets=ScaleJets(ev.bjets,ev.default_JES_direction);
  //     ev.JES_direction=ev.default_JES_direction;
  //   }
  // }

  // if(typeid(*v)==typeid(VariationJER)){
  //   const VariationJER* vv=static_cast<const VariationJER*>(&(*v));
  //   if(ev.JER_direction!=vv->direction){
  //     ev.jets=SmearJets(ev.jets,vv->direction);
  //     ev.bjets=SmearJets(ev.bjets,vv->direction);
  //     ev.JER_direction=vv->direction;
  //   }
  // }else{
  //   if(ev.JER_direction!=ev.default_JER_direction){
  //     ev.jets=SmearJets(ev.jets,ev.default_JER_direction);
  //     ev.bjets=SmearJets(ev.bjets,ev.default_JER_direction);
  //     ev.JER_direction=ev.default_JER_direction;
  //   }
  // }
}

void HSAnalyzerCore::FillHists(HSEvent& ev){
  TLorentzVector dilepton=*ev.lepton0+*ev.lepton1;
  double weight=ev.weight;
  TString pre=ev.prefix+ev.hprefix;
  TString suf=ev.suffix+ev.vsuffix;
  FillHist(pre+"mass"+suf,dilepton.M(),weight,300,60,120);
  if(dilepton.M()>76&&dilepton.M()<106){
    FillHist(pre+"l0pt"+suf,ev.lepton0->Pt(),weight,100,0,100);
    FillHist(pre+"l1pt"+suf,ev.lepton1->Pt(),weight,100,0,100);
    FillHist(pre+"lpt"+suf,ev.lepton0->Pt(),weight,100,0,100);
    FillHist(pre+"lpt"+suf,ev.lepton1->Pt(),weight,100,0,100);
    FillHist(pre+"leta"+suf,ev.lepton0->Eta(),weight,50,-2.5,2.5);
    FillHist(pre+"leta"+suf,ev.lepton1->Eta(),weight,50,-2.5,2.5);
    FillHist(pre+"llpt"+suf,dilepton.Pt(),weight,100,0,100);
  }
}
HSEvent HSAnalyzerCore::MakeHSEvent(TString channel,TString option){
  HSEvent ev;
  ev.SetChannel(channel);
  ev.option=option;
  ev.SetGens(gens);
  ev.hprefix="";
  ev.w.lumiweight=reductionweight;
  ev.w.PUweight=1;  ev.w.PUweight_up=1;  ev.w.PUweight_down=1;
  ev.w.prefireweight=1;  ev.w.prefireweight_up=1;  ev.w.prefireweight_down=1;
  ev.w.z0weight=1;
  ev.w.zptweight=1;
  ev.w.weakweight=1;
  ev.w.topptweight=1;
  if(!IsDATA){
    ev.w.lumiweight*=MCweight()*_event.GetTriggerLumi("Full");
    //ev.w.PUweight=mcCorr->GetPileUpWeight(nPileUp,0);
    //ev.w.PUweight_up=mcCorr->GetPileUpWeight(nPileUp,1);
    //ev.w.PUweight_down=mcCorr->GetPileUpWeight(nPileUp,-1);
    //ev.w.z0weight=GetZ0Weight(vertex_Z);
    //ev.w.prefireweight=L1PrefireReweight_Central;
    //ev.w.prefireweight_up=L1PrefireReweight_Up;
    //ev.w.prefireweight_down=L1PrefireReweight_Down;
    if(IsDYSample){
      if(abs(lhe_l0.PdgId())==11||abs(lhe_l0.PdgId())==13){
        TLorentzVector genZ=(gen_l0+gen_l1);
	if(fZptCorrection){
	  ev.w.zptweight=fZptCorrection->GetZptWeight(genZ.Pt(),genZ.Rapidity());
	  ev.w.zptweight_g=fZptCorrection->GetZptWeight(genZ.Pt());
	  ev.w.zptweight_gy=fZptCorrection->GetZptWeight(genZ.Pt(),genZ.Rapidity());
	  ev.w.zptweight_gym=fZptCorrection->GetZptWeight(genZ.Pt(),genZ.Rapidity(),genZ.M());
	}
	//ev.w.weakweight=GetDYWeakWeight(genZ.M());
      }else ev.hprefix+="tau_";
    }
    if(IsTTSample){
      //ev.w.topptweight=mcCorr->GetTopPtReweight(gens);
    }
  }

  ev.prefix=ev.channel+GetEraShort()+"/";

  if(ev.channel=="mu"){
    //ev.k.muonTrackingSF="Muon_Tracking";
    //ev.k.muonRECOSF="Muon_RECO";
    ev.SetMuonKeys("Muon_MediumID_trkIsoLoose","",{"IsoMu24_MediumID_trkIsoLoose"});
    //ev.SetMuons(MuonMomentumCorrection(SMPGetMuons("POGMediumWithLooseTrkIso",8.0,2.4),ev.muonmomentum_set,ev.muonmomentum_mem));
    RVec<Muon> allmuons=MuonMomentumCorrection(GetAllMuons(),0,0);
    RVec<Muon> muons_id=SelectMuons(allmuons,Muon::MuonID::POG_MEDIUM,0,2.4);
    RVec<Muon> muons;
    if(ev.option.Contains("Jpsi")){
      muons=muons_id;
      ev.SetLeptonPtCut(24,0);
    }else{
      muons=SelectMuons(muons_id,Muon::MuonID::POG_TKISO_LOOSE,0,2.4);
      ev.SetLeptonPtCut(26,10);
    }
    sort(muons.begin(),muons.end(),PtComparing);
    ev.SetMuons(muons);
    if(GetEraShort()=="2016a"){
      ev.triggers={"HLT_IsoMu24","HLT_IsoTkMu24"};
    }else if(GetEraShort()=="2016b"){
      ev.triggers={"HLT_IsoMu24","HLT_IsoTkMu24"};
    }else if(GetEraShort()=="2017"){
      ev.triggers={"HLT_IsoMu24","HLT_IsoMu27"};
      ev.k.triggerSF={"IsoMu24_MediumID_trkIsoLoose","IsoMu27_MediumID_trkIsoLoose"};
    }else if(GetEraShort()=="2018"){
      ev.triggers={"HLT_IsoMu24"};
      ev.SetMuonKeys("","",{});
    }else{
      ev.triggers={"HLT_IsoMu24"};
    }
  }else if(ev.channel=="mm"){
    ev.k.muonTrackingSF="Muon_Tracking";
    ev.k.muonRECOSF="Muon_RECO";
    ev.SetMuonKeys("Muon_MediumID_trkIsoLoose","",{"Mu17Leg1_MediumID_trkIsoLoose","Mu8Leg2_MediumID_trkIsoLoose"});
    //ev.SetMuons(MuonMomentumCorrection(SMPGetMuons("POGMediumWithLooseTrkIso",8.0,2.4),ev.muonmomentum_set,ev.muonmomentum_mem));
    ev.SetLeptonPtCut(20,10);
    if(GetEraShort()=="2016a"){
      ev.triggers={"HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL","HLT_Mu17_TrkIsoVVL_TkMu8_TrkIsoVVL","HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ","HLT_Mu17_TrkIsoVVL_TkMu8_TrkIsoVVL_DZ","HLT_TkMu17_TrkIsoVVL_TkMu8_TrkIsoVVL","HLT_TkMu17_TrkIsoVVL_TkMu8_TrkIsoVVL_DZ",};
    }else if(GetEraShort()=="2016b"){
      ev.triggers={"HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL","HLT_Mu17_TrkIsoVVL_TkMu8_TrkIsoVVL","HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ","HLT_Mu17_TrkIsoVVL_TkMu8_TrkIsoVVL_DZ","HLT_TkMu17_TrkIsoVVL_TkMu8_TrkIsoVVL","HLT_TkMu17_TrkIsoVVL_TkMu8_TrkIsoVVL_DZ",};
      ev.k.DZSF="DZ_MediumID_trkIsoLoose";
    }else if(GetEraShort()=="2017"){
      ev.triggers={"HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ_Mass8"};
      ev.k.DZSF="DZ_MediumID_trkIsoLoose";
    }else if(GetEraShort()=="2018"){
      ev.triggers={"HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ_Mass3p8"};
      ev.k.DZSF="DZ_MediumID_trkIsoLoose";
    }
  }
  return ev;
}

void HSAnalyzerCore::GetAFBGenParticles(const RVec<Gen>& gens,Gen& parton0,Gen& parton1,Gen& l0,Gen& l1,int mode){
  //mode 0:bare 1:dressed01 2:dressed04 3:beforeFSR
  // if(!IsDYSample&&!MCSample.Contains("GamGamToLL")&&!MCSample.Contains("TTLL")){
  //   cout <<"[SMPAnalyzerCore::GetAFBGenParticles] this is only for dilepton event"<<endl;
  //   exit(EXIT_FAILURE);
  // }
  parton0=Gen();
  parton1=Gen();
  l0=Gen();
  l1=Gen();
  RVec<const Gen*> leptons;
  RVec<const Gen*> photons;
  int ngen=gens.size();
  for(int i=0;i<ngen;i++){
    if(!gens.at(i).isPrompt()) continue;
    int genpid=gens.at(i).PID();
    if(gens.at(i).isHardProcess()){
      if(abs(genpid)<7||genpid==21||genpid==22){
        if(parton0.IsEmpty()) parton0=gens[i];
        else if(parton1.IsEmpty()) parton1=gens[i];
      }
    }
    if(gens.at(i).Status()==1){
      if(abs(genpid)==11||abs(genpid)==13) leptons.push_back(&gens[i]);
      else if(gens.at(i).PID()==22) photons.push_back(&gens[i]);
    }
  }
  int nlepton=leptons.size();
  const double maxdr=0.4;
  for(int i=0;i<nlepton;i++){
    if(leptons[i]->PID()!=lhe_l0.PdgId()) continue;
    if(leptons[i]->DeltaR(lhe_l0)>maxdr) continue;
    if( fabs(leptons[i]->E()-lhe_l0.E()) < fabs(l0.E()-lhe_l0.E()) ){
      l0=*leptons[i];
    }
  }
  if(l0.PID()==0){
    for(int i=0;i<nlepton;i++){
      if(leptons[i]->PID()!=lhe_l0.PdgId()) continue;
      if(l0.PID()==0 || leptons[i]->DeltaR(lhe_l0)<l0.DeltaR(lhe_l0)){
        l0=*leptons[i];
      }
    }
  }
  for(int i=0;i<nlepton;i++){
    if(leptons[i]->PID()!=lhe_l1.PdgId()) continue;
    if(leptons[i]->DeltaR(lhe_l1)>maxdr) continue;
    if( fabs(leptons[i]->E()-lhe_l1.E()) < fabs(l1.E()-lhe_l1.E()) ){
      l1=*leptons[i];
    }
  }
  if(l1.PID()==0){
    for(int i=0;i<nlepton;i++){
      if(leptons[i]->PID()!=lhe_l1.PdgId()) continue;
      if(l1.PID()==0 || leptons[i]->DeltaR(lhe_l1)<l1.DeltaR(lhe_l1)){
        l1=*leptons[i];
      }
    }
  }
  if(l0.Pt()<l1.Pt()){
    Gen tmp=l0;
    l0=l1;
    l1=tmp;
  }
  if(mode>=3){
    if(nlepton>=4){
      for(int i=0;i<nlepton;i++){
        if(leptons[i]->Index()==l0.Index()||leptons[i]->Index()==l1.Index()) continue;
        for(int j=i+1;j<nlepton;j++){
          if(leptons[j]->Index()==l0.Index()||leptons[j]->Index()==l1.Index()) continue;
          if(!(leptons[i]->PID()+leptons[j]->PID()==0)) continue;
          RVec<int> history_i=TrackGenSelfHistory(*leptons[i],gens);
          RVec<int> history_j=TrackGenSelfHistory(*leptons[j],gens);
          if(history_i.at(1)==history_j.at(1)){
            photons.push_back(leptons[i]);
            photons.push_back(leptons[j]);
          }
        }
      }
    }
    for(const auto& photon:photons){
      RVec<int> history=TrackGenSelfHistory(*photon,gens);
      if(gens[history.at(1)].PID()==l0.PID()) l0+=*photon;
      else if(gens[history.at(1)].PID()==l1.PID()) l1+=*photon;
      else if(gens[history.at(1)].PID()==23){ // for minnlo+photos
        if(photon->DeltaR(l0)<photon->DeltaR(l1)) l0+=*photon;
        else l1+=*photon;
      }
    }
  }else if(mode>=1){
    double delr=mode==1?0.1:0.4;
    for(const auto& photon:photons){
      if(l0.DeltaR(*photon)>delr&&l1.DeltaR(*photon)>delr) continue;
      if(l0.DeltaR(*photon)<l1.DeltaR(*photon)) l0+=*photon;
      else l1+=*photon;
    }
  }
}

void HSAnalyzerCore::GetAFBLHEParticles(const RVec<LHE>& lhes,LHE& p0,LHE& p1,LHE& l0,LHE& l1,LHE& j0){
  // if(!IsDYSample&&!MCSample.Contains("GamGamToLL")&&!MCSample.Contains("TTLL")){
  //   cout <<"[AFBAnalyzer::GetAFBLHEParticles] this is only for dilepton event"<<endl;
  //   exit(EXIT_FAILURE);
  // }
  p0=LHE();
  p1=LHE();
  l0=LHE();
  l1=LHE();
  j0=LHE();
  if(!lhes.size()) return;
  for(int i=0;i<(int)lhes.size();i++){
    if(p0.PdgId()==-999&&lhes[i].Status()==-1&&lhes[i].Eta()>0) p0=lhes[i];
    if(p1.PdgId()==-999&&lhes[i].Status()==-1&&lhes[i].Eta()<0) p1=lhes[i];
    if(l0.PdgId()==-999&&(abs(lhes[i].PdgId())==11||abs(lhes[i].PdgId())==13||abs(lhes[i].PdgId())==15)) l0=lhes[i];
    if(l0.PdgId()&&(abs(lhes[i].PdgId())==11||abs(lhes[i].PdgId())==13||abs(lhes[i].PdgId())==15)) l1=lhes[i];
    if(lhes[i].Status()==1)
      if(abs(lhes[i].PdgId())<=6||lhes[i].PdgId()==21)
        if(lhes[i].Pt()>j0.Pt()) j0=lhes[i];
  }
  if(p0.PdgId()==0||p1.PdgId()==0||l0.PdgId()==0||l1.PdgId()==0){
    cout <<"[AFBAnalyzer::GetLHEParticles] something is wrong"<<endl;
    exit(EXIT_FAILURE);
  }
  if(l0.Pt()<l1.Pt()){
    LHE temp=l0;
    l0=l1;
    l1=temp;
  }
}
TString HSAnalyzerCore::GetEraShort() const {
  if(DataEra=="2016preVFP") return "2016a";
  else if(DataEra=="2016postVFP") return "2016b";
  else return DataEra;
}
bool HSAnalyzerCore::PassSLT(const Lepton* lep) const{
  if(!lep) return false;
  if(lep->LeptonFlavour()==Lepton::FLAVOR::MUON){
    for(int i=0;i<nTrigObj;i++){
      if(TrigObj_id[i]!=13) continue;
      TLorentzVector obj;
      obj.SetPtEtaPhiM(TrigObj_pt[i],TrigObj_eta[i],TrigObj_phi[i],0);
      if(lep->DeltaR(obj)>0.2) continue;
      if(obj.Pt()<24) continue;
      if(TrigObj_filterBits[i]&(1<<3)) return true;
    }
  }
  return false;
}

void HSAnalyzerCore::SetupEfficiency(){
  TString configpath=getenv("SKNANO_HOME")+TString("/external/EfficiencyTool/eff")+GetEra()+".conf";
  if(IsExists(configpath)){
    fEff=new EfficiencyTool(configpath);
  }
}
void HSAnalyzerCore::DeleteEfficiency(){
  if(fEff) delete fEff;
}

// ZptWeight
void HSAnalyzerCore::SetupZptWeight(){
  TString _MCSample=MCSample;
  if(MCSample.Contains("MiNNLO")) _MCSample="MiNNLO";
  if(MCSample.Contains("10to50")) _MCSample.ReplaceAll("10to50","");
  TString zptpath=(TString)getenv("SKNANO_HOME")+"/external/ZptCorrection/ZptWeight_"+_MCSample+".root";
  if(IsExists(zptpath)){
    cout<<"[HSAnalyzerCore::SetupZptWeight] using file "+zptpath<<endl;
  }else{
    cout<<"[HSAnalyzerCore::SetupZptWeight] no "+zptpath<<endl;
    return;
  }
  DeleteZptWeight();
  fZptCorrection=new ZptCorrection(zptpath);
}
void HSAnalyzerCore::DeleteZptWeight(){
  if(fZptCorrection) delete fZptCorrection;
}

//RoccoR
void HSAnalyzerCore::SetupRoccoR(){
  cout<<"[HSAnalyzerCore::SetupRoccoR] setting Rocheseter Correction"<<endl;
  TString erashort=GetEraShort();

  TString rocpath=TString(getenv("SKNANO_HOME"))+"/external/RoccoR/RoccoR"+GetEra()+".txt"; //roccor for minnlo
  if(IsExists(rocpath)) roc=new RoccoR(rocpath.Data());
  else cout<<"[HSAnalyzerCore::SetupRoccoR] no "+rocpath<<endl;

  // TString rocelepath=TString(getenv("SKFlat_WD"))+"/external/Aepcor/e_"+erashort(2,3)+"UL_1.txt";
  // if(IsExists(rocelepath)){
  //   rocele=new Aepcor;
  //   rocele->init(rocelepath.Data(),Aepres::CB);
  // }
  // else cout<<"[HSAnalyzerCore::SetupRoccoR] no "+rocelepath<<endl;

  // TString rocresidualpath=TString(getenv("DATA_DIR"))+"/"+GetEra()+"/SMP/RoccorResidual.root";
  // if(IsExists(rocresidualpath)){
  //   TFile f(rocresidualpath);
  //   for(TString suffix:{"_scale","_centralRes","_leftFrac","_leftRes","_rightFrac","_rightRes"}){
  //     fRoccorResidual["electron"+suffix]=(TH1*)f.Get("ee"+GetEraShort()+suffix);
  //     fRoccorResidual["muon"+suffix]=(TH1*)f.Get("mm"+GetEraShort()+suffix);
  //   }
  //   for(auto& [_,h]:fRoccorResidual){
  //     if(h){
  //       h->SetDirectory(0);
  //     }
  //   }
  // }
  // else cout<<"[HSAnalyzerCore::SetupRoccoR] no "+rocresidualpath<<endl;
}
double HSAnalyzerCore::MuonMomentumCorrection(const Muon& muon,int set,int member){
  double rc=1.;
  if(IsDATA){
    rc=roc->kScaleDT(muon.Charge(),muon.UncorrPt(),muon.Eta(),muon.Phi(),set,member);
  }else{
    Gen gen=GetGenMatchedLepton(muon,gens);
    if(gen.IsEmpty()){
      // gRandom->SetSeed((run<<15)+(lumi<<10)+(event<<5)+muon.Eta()*100);
      // double u=gRandom->Rndm();
      // rc=roc->kSmearMC(muon.Charge(),muon.MiniAODPt(),muon.Eta(),muon.Phi(),muon.TrackerLayers(),u,set,member);
      rc=roc->kScaleMC(muon.Charge(),muon.UncorrPt(),muon.Eta(),muon.Phi(),set,member);
    }else{
      rc=roc->kSpreadMC(muon.Charge(),muon.UncorrPt(),muon.Eta(),muon.Phi(),gen.Pt(),set,member);
    }
  }
  return rc;
}

RVec<Muon> HSAnalyzerCore::MuonMomentumCorrection(const RVec<Muon>& muons,int set,int member,bool sort){
  if(!roc) return RVec<Muon>(muons);
  RVec<Muon> out;
  for(auto muon:muons){
    if(set>=0){
      muon*=MuonMomentumCorrection(muon,set,member)*muon.UncorrPt()/muon.Pt();
    }else if(set==-1){
      muon*=muon.UncorrPt()/muon.Pt();
    // }else if(set==-2){
    //   double rc=MuonMomentumCorrection(muon,0,0);
    //   if(fRoccorResidual.find("muon_scale")!=fRoccorResidual.end() && fRoccorResidual["muon_scale"]){
    //     double eta=fabs(muon.Eta());
    //     if(eta>=2.4) eta=2.39;
    //     int ibin=fRoccorResidual["muon_scale"]->FindBin(eta);
    //     if(IsDATA){
    //       double scale=1/(1+fRoccorResidual["muon_scale"]->GetBinContent(ibin));
    //       rc*=scale;
    //     }
    //     gRandom->SetSeed((run<<15)+(lumi<<10)+(event<<5)+muon.Eta()*101);
    //     double u=gRandom->Rndm();
    //     double centralRes=fRoccorResidual["muon_centralRes"]->GetBinContent(ibin);
    //     double leftRes=fRoccorResidual["muon_leftRes"]->GetBinContent(ibin);
    //     double rightRes=fRoccorResidual["muon_rightRes"]->GetBinContent(ibin);
    //     if(u<fRoccorResidual["muon_leftFrac"]->GetBinContent(ibin) && (leftRes>0)^IsDATA ){
    //       rc*=1-fabs(gRandom->Gaus(0,fabs(leftRes)));
    //     }else if(1-u<fRoccorResidual["muon_rightFrac"]->GetBinContent(ibin) && (rightRes>0)^IsDATA ){
    //       rc*=1+fabs(gRandom->Gaus(0,fabs(rightRes)));
    //     }else if((centralRes>0)^IsDATA){
    //       rc*=gRandom->Gaus(1,fabs(centralRes));
    //     }
    //   }
    //   muon.SetPtEtaPhiM(muon.UncorrPt()*rc,muon.Eta(),muon.Phi(),muon.M());
    }
    out.push_back(muon);
  }
  if(sort) std::sort(out.begin(),out.end(),PtComparing);
  return out;
}

double HSAnalyzerCore::GetLeptonTriggerSF(TString triggerSF_key,const RVec<Lepton*>& leps,int set,int mem,TString option){
  if(IsDATA) return 1;
  if(triggerSF_key=="") return 1;
  if(triggerSF_key=="Default") return 1;

  double data_eff=1.,sim_eff=1.;
  for(const auto& lep:leps){
    if(!lep) continue;
    data_eff*=1-fEff->GetDataEfficiency(triggerSF_key,lep,set,mem,option);
    sim_eff*=1-fEff->GetSimEfficiency(triggerSF_key,lep,set,mem,option);
  }
  data_eff=1-data_eff;
  sim_eff=1-sim_eff;
  if(sim_eff==0) return 1.;
  else return data_eff/sim_eff;
}
void HSAnalyzerCore::EvalIDSF(HSEvent& ev){
  if(!IsDATA){
    // if(ev.variationbits&EfficiencyWeight){
    //   ev.w.electronRECOSF_sys=Make2DWeights(fEff->GetStructure(ev.k.electronRECOSF));
    //   ev.w.electronIDSF_sys=Make2DWeights(fEff->GetStructure(ev.k.electronIDSF));
    //   ev.w.muonTrackingSF_sys=Make2DWeights(fEff->GetStructure(ev.k.muonTrackingSF));
    //   ev.w.muonRECOSF_sys=Make2DWeights(fEff->GetStructure(ev.k.muonRECOSF));
    //   ev.w.muonIDSF_sys=Make2DWeights(fEff->GetStructure(ev.k.muonIDSF));
    //   ev.w.muonISOSF_sys=Make2DWeights(fEff->GetStructure(ev.k.muonISOSF));
    // }
    for(const Lepton* lepton:ev.leptons){
      if(!lepton) continue;
      if(lepton->LeptonFlavour()==Lepton::ELECTRON){
        const Electron* electron=(const Electron*)lepton;
        ev.w.electronRECOSF*=fEff->GetEfficiencySF(ev.k.electronRECOSF,electron,0,0);
        // if(ev.variationbits&EfficiencyWeight){
        //   int nset=ev.w.electronRECOSF_sys.size();
        //   for(int s=0;s<nset;s++){
        //     int nmem=ev.w.electronRECOSF_sys[s].size();
        //     for(int m=0;m<nmem;m++){
        //       ev.w.electronRECOSF_sys[s][m]*=fEff->GetEfficiencySF(ev.k.electronRECOSF,electron,s,m);
        //     }
        //   }
        // }
        ev.w.electronIDSF*=fEff->GetEfficiencySF(ev.k.electronIDSF,electron,0,0);
        ev.w.electronIDSF*=fEff->GetEfficiencySF(ev.k.electronIDSF2,electron,0,0);
        // if(ev.variationbits&EfficiencyWeight){
        //   int nset=ev.w.electronIDSF_sys.size();
        //   for(int s=0;s<nset;s++){
        //     int nmem=ev.w.electronIDSF_sys[s].size();
        //     for(int m=0;m<nmem;m++){
        //       ev.w.electronIDSF_sys[s][m]*=fEff->GetEfficiencySF(ev.k.electronIDSF,electron,s,m);
        //       // electronIDSF2 is for the selective charge ID
        //       if(fEff->Get(ev.k.electronIDSF2)){
        //         if(s<(int)fEff->Get(ev.k.electronIDSF2)->fDataPlus.size())
        //           ev.w.electronIDSF_sys[s][m]*=fEff->GetEfficiencySF(ev.k.electronIDSF2,electron,s,m);
        //         else
        //           ev.w.electronIDSF_sys[s][m]*=fEff->GetEfficiencySF(ev.k.electronIDSF2,electron,0,0);
        //       }
        //     }
        //   }
        // }
      }else if(lepton->LeptonFlavour()==Lepton::MUON){
        const Muon* muon=(const Muon*)lepton;
        ev.w.muonTrackingSF*=fEff->GetEfficiencySF(ev.k.muonTrackingSF,muon,0,0);
        // if(ev.variationbits&EfficiencyWeight){
        //   int nset=ev.w.muonTrackingSF_sys.size();
        //   for(int s=0;s<nset;s++){
        //     int nmem=ev.w.muonTrackingSF_sys[s].size();
        //     for(int m=0;m<nmem;m++){
        //       ev.w.muonTrackingSF_sys[s][m]*=fEff->GetEfficiencySF(ev.k.muonTrackingSF,muon,s,m);
        //     }
        //   }
        // }
        ev.w.muonRECOSF*=fEff->GetEfficiencySF(ev.k.muonRECOSF,muon,0,0);
        // if(ev.variationbits&EfficiencyWeight){
        //   int nset=ev.w.muonRECOSF_sys.size();
        //   for(int s=0;s<nset;s++){
        //     int nmem=ev.w.muonRECOSF_sys[s].size();
        //     for(int m=0;m<nmem;m++){
        //       ev.w.muonRECOSF_sys[s][m]*=fEff->GetEfficiencySF(ev.k.muonRECOSF,muon,s,m);
        //     }
        //   }
        // }
        ev.w.muonIDSF*=fEff->GetEfficiencySF(ev.k.muonIDSF,muon,0,0);
        // if(ev.variationbits&EfficiencyWeight){
        //   int nset=ev.w.muonIDSF_sys.size();
        //   for(int s=0;s<nset;s++){
        //     int nmem=ev.w.muonIDSF_sys[s].size();
        //     for(int m=0;m<nmem;m++){
        //       ev.w.muonIDSF_sys[s][m]*=fEff->GetEfficiencySF(ev.k.muonIDSF,muon,s,m);
        //     }
        //   }
        // }
        ev.w.muonISOSF*=fEff->GetEfficiencySF(ev.k.muonISOSF,muon,0,0);
        // if(ev.variationbits&EfficiencyWeight){
        //   int nset=ev.w.muonISOSF_sys.size();
        //   for(int s=0;s<nset;s++){
        //     int nmem=ev.w.muonISOSF_sys[s].size();
        //     for(int m=0;m<nmem;m++){
        //       ev.w.muonISOSF_sys[s][m]*=fEff->GetEfficiencySF(ev.k.muonISOSF,muon,s,m);
        //     }
        //   }
        // }
      }
    }
  }
  // ev.w.CFSF=GetCFSF(p,0);
  // ev.w.CFSF_up=GetCFSF(p,1);
  // ev.w.CFSF_down=GetCFSF(p,-1);
  // ev.w.fakeTF=1.;
  // ev.w.fakeTF_up=1.;
  // ev.w.fakeTF_down=1.;
  // if(ev.hprefix.Contains("fake_")){
  //   ev.w.fakeTF=GetFakeTF(p,"",0);
  //   ev.w.fakeTF_up=GetFakeTF(p,"",1);
  //   ev.w.fakeTF_down=GetFakeTF(p,"",-1);
  // }
}
void HSAnalyzerCore::EvalTriggerSF(HSEvent& ev){
  if(!IsDATA){
    RVec<Lepton*> triggerables=ev.leptons;
    if(ev.k.triggerSF.size()){
      // if(ev.variationbits&EfficiencyWeight){
      //   ev.w.triggerSF_sys=Make2DWeights(fEff->GetStructure(ev.k.triggerSF[0]));
      // }
    }
    if(ev.k.triggerSF.size()==1){
      ev.w.triggerSF*=GetLeptonTriggerSF(ev.k.triggerSF[0],triggerables,0,0);
      // ev.w.triggerSF_mode1*=GetLeptonTriggerSF(ev.k.triggerSF[0],triggerables_mode1,0,0);
      // ev.w.triggerSF_interpolation*=GetLeptonTriggerSF(ev.k.triggerSF[0],triggerables,0,0,"interpolation");
      // if(ev.variationbits&EfficiencyWeight){
      //   int nset=ev.w.triggerSF_sys.size();
      //   for(int s=0;s<nset;s++){
      //     int nmem=ev.w.triggerSF_sys[s].size();
      //     for(int m=0;m<nmem;m++){
      //       ev.w.triggerSF_sys[s][m]*=GetLeptonTriggerSF(ev.k.triggerSF[0],triggerables,s,m);
      //     }
      //   }
      // }
    }else if(ev.k.triggerSF.size()==2){
      // if(GetPtThreshold(ev.k.triggerSF[0])<GetPtThreshold(ev.k.triggerSF[1])){
      //   ev.w.triggerSF*=GetLeptonTriggerORSF(p,triggerables,0,0);
      //   ev.w.triggerSF_mode1*=GetLeptonTriggerORSF(p,triggerables_mode1,0,0);
      //   ev.w.triggerSF_interpolation*=GetLeptonTriggerORSF(p,triggerables,0,0,"interpolation");
      //   if(ev.variationbits&EfficiencyWeight){
      //     int nset=ev.w.triggerSF_sys.size();
      //     for(int s=0;s<nset;s++){
      //       int nmem=ev.w.triggerSF_sys[s].size();
      //       for(int m=0;m<nmem;m++){
      //         ev.w.triggerSF_sys[s][m]*=GetLeptonTriggerORSF(p,triggerables,s,m);
      //       }
      //     }
      //   }
      // }else{
      //   ev.w.triggerSF*=GetDileptonTriggerSF(ev.k.triggerSF[0],ev.k.triggerSF[1],ev.k.DZSF,triggerables,0,0);
      //   ev.w.triggerSF_mode1*=GetDileptonTriggerSF(ev.k.triggerSF[0],ev.k.triggerSF[1],ev.k.DZSF,triggerables_mode1,0,0);
      //   ev.w.triggerSF_interpolation*=GetDileptonTriggerSF(ev.k.triggerSF[0],ev.k.triggerSF[1],ev.k.DZSF,triggerables_mode1,0,0,"interpolation");
      //   if(ev.variationbits&EfficiencyWeight){
      //     int nset=ev.w.triggerSF_sys.size();
      //     for(int s=0;s<nset;s++){
      //       int nmem=ev.w.triggerSF_sys[s].size();
      //       for(int m=0;m<nmem;m++){
      //         ev.w.triggerSF_sys[s][m]*=GetDileptonTriggerSF(ev.k.triggerSF[0],ev.k.triggerSF[1],ev.k.DZSF,triggerables,s,m);
      //       }
      //     }
      //   }
      // }
    }
  }
}
bool HSAnalyzerCore::PassSelection(HSEvent& ev,bool cutflow){
  double weight=ev.w.lumiweight;
  if(cutflow) FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"lumi",weight);

  bool passTrigger=false;
  for(auto& trigger:ev.triggers){
    passTrigger|=_event.PassTrigger(trigger);
  }
  if(!passTrigger) return false;
  if(cutflow) FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"trigger",weight);

  //if(!PassMETFilter()) return false;
  if(cutflow) FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"METfilter",weight);

  if(ev.c.nelectronmax>=0&&(int)ev.electrons.size()>ev.c.nelectronmax) return false;
  if(ev.c.nmuonmax>=0&&(int)ev.muons.size()>ev.c.nmuonmax) return false;

  if(ev.c.nleptonmin>=2)
    if(!ev.lepton0||!ev.lepton1) return false;
  if(ev.c.nleptonmin==1)
    if(!ev.lepton0) return false;

  if(cutflow) FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"Dilepton",weight);

  if(ev.c.lepton0pt>0){
    if(ev.lepton0->Pt()<ev.c.lepton0pt) return false;
  }
  if(ev.c.lepton1pt>0){
    if(ev.lepton1->Pt()<ev.c.lepton1pt) return false;
  }
  if(ev.c.muon0pt>0){
    if(ev.muons.size()<1) return false;
    if(ev.muons.at(0).Pt()<ev.c.muon0pt) return false;
  }
  if(ev.c.muon1pt>0){
    if(ev.muons.size()<2) return false;
    if(ev.muons.at(1).Pt()<ev.c.muon1pt) return false;
  }
  if(ev.c.amuon0pt>0){
    if(ev.amuons.size()<1) return false;
    if(ev.amuons.at(0).Pt()<ev.c.amuon0pt) return false;
  }
  if(ev.c.amuon1pt>0){
    if(ev.amuons.size()<2) return false;
    if(ev.amuons.at(1).Pt()<ev.c.amuon1pt) return false;
  }
  if(ev.c.electron0pt>0){
    if(ev.electrons.size()<1) return false;
    if(ev.electrons.at(0).Pt()<ev.c.electron0pt) return false;
  }
  if(ev.c.electron1pt>0){
    if(ev.electrons.size()<2) return false;
    if(ev.electrons.at(1).Pt()<ev.c.electron1pt) return false;
  }
  if(ev.c.aelectron0pt>0){
    if(ev.aelectrons.size()<1) return false;
    if(ev.aelectrons.at(0).Pt()<ev.c.aelectron0pt) return false;
  }
  if(ev.c.aelectron1pt>0){
    if(ev.aelectrons.size()<2) return false;
    if(ev.aelectrons.at(1).Pt()<ev.c.aelectron1pt) return false;
  }
  if(cutflow) FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"LepPtCut",weight);

  if(cutflow) FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"charge",weight);

  // if(ev.option.Contains("triggermatching")){
  //   if(ev.triggers.size()){
  //     if(ev.triggers.at(0).Contains(TRegexp("HLT_[Tk]*Mu17_TrkIsoVVL_[Tk]*Mu8_TrkIsoVVL"))){
  //       if(ev.lepton0->LeptonFlavour()!=Lepton::MUON) return false;
  //       if(ev.lepton1->LeptonFlavour()!=Lepton::MUON) return false;
  //       Muon *muon0=(Muon*)ev.lepton0,*muon1=(Muon*)ev.lepton1;
  //       if(!PassDLT1(muon0)&&!PassDLT1(muon1)) return false;
  //       if(!PassDLT2(muon0)||!PassDLT2(muon1)) return false;
  //     }else if(ev.triggers.at(0).Contains("HLT_Ele23_Ele12_CaloIdL_TrackIdL_IsoVL")){
  //       if(ev.lepton0->LeptonFlavour()!=Lepton::ELECTRON) return false;
  //       if(ev.lepton1->LeptonFlavour()!=Lepton::ELECTRON) return false;
  //       Electron *electron0=(Electron*)ev.lepton0,*electron1=(Electron*)ev.lepton1;
  //       if(!PassDLT1(electron0)&&!PassDLT1(electron1)) return false;
  //       if(!PassDLT2(electron0)||!PassDLT2(electron1)) return false;
  //     }else if(ev.channel=="mj"||ev.channel=="Mj"){
  //       bool passor=false;
  //       for(auto trigger:ev.triggers){
  //         if(((Muon*)ev.lepton0)->PassPath(trigger)) passor=true;
  //       }
  //       if(!passor) return false;
  //     }else{
  //       cout<<"[HSAnalyzerCore::PassSelection] trigger matching for "<<ev.triggers.at(0)<<" is not implemented"<<endl;
  //       exit(EXIT_FAILURE);
  //     }
  //   }else{
  //     cout<<"[HSAnalyzerCore::PassSelection] no trigger for trigger matching"<<endl;
  //     exit(EXIT_FAILURE);
  //   }
  //   if(cutflow) FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"TriggerMatching",weight);
  // }
  // if(ev.option.Contains("strictorder")){
  //   vector<Lepton*> leptons;
  //   vector<Lepton*> electrons=MakeLeptonPointerVector(ev.electrons);
  //   vector<Lepton*> aelectrons=MakeLeptonPointerVector(ev.aelectrons);
  //   vector<Lepton*> muons=MakeLeptonPointerVector(ev.muons);
  //   vector<Lepton*> amuons=MakeLeptonPointerVector(ev.amuons);
  //   leptons.insert(leptons.end(),electrons.begin(),electrons.end());
  //   leptons.insert(leptons.end(),aelectrons.begin(),aelectrons.end());
  //   leptons.insert(leptons.end(),muons.begin(),muons.end());
  //   leptons.insert(leptons.end(),amuons.begin(),amuons.end());
  //   std::sort(leptons.begin(),leptons.end(),PtComparingPtr);
  //   if(ev.c.nleptonmin>=1&&leptons.at(0)!=ev.lepton0) return false;
  //   if(ev.c.nleptonmin>=2&&leptons.at(1)!=ev.lepton1) return false;
  //   if(cutflow) FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"StrictOrder",weight);
  // }

  if(cutflow){
    weight*=ev.w.PUweight;
    FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"PU",weight);
    weight*=ev.w.prefireweight;
    FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"prefire",weight);
    weight*=ev.w.zptweight;
    FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"zpt",weight);
    weight*=ev.w.weakweight;
    FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"weak",weight);
    weight*=ev.w.electronRECOSF*ev.w.muonRECOSF;
    FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"RECOSF",weight);
    weight*=ev.w.electronIDSF*ev.w.muonIDSF;
    FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"IDSF",weight);
    weight*=ev.w.triggerSF;
    FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"triggerSF",weight);
    weight*=ev.w.CFSF;
    FillCutflow(ev.prefix+ev.hprefix+"cutflow"+ev.suffix,"CFSF",weight);
  }
  return true;
}

void HSAnalyzerCore::AddVariationWeight(Variations& v,TString suffix,double weight){
  v[suffix]=std::make_unique<VariationWeight>(weight);
}
void HSAnalyzerCore::AddVariationMuonMomentum(Variations& v,TString suffix,int set,int mem){
  v[suffix]=std::make_unique<VariationMuonMomentum>(set,mem);
}
void HSAnalyzerCore::AddVariationElectronEnergy(Variations& v,TString suffix,int set,int mem){
  v[suffix]=std::make_unique<VariationElectronEnergy>(set,mem);
}
void HSAnalyzerCore::AddVariationJES(Variations& v,TString suffix,int direction){
  v[suffix]=std::make_unique<VariationJES>(direction);
}
void HSAnalyzerCore::AddVariationJER(Variations& v,TString suffix,int direction){
  v[suffix]=std::make_unique<VariationJER>(direction);
}

void HSAnalyzerCore::FillCutflow(TString histname,TString label,double weight){
  TH1* hist=NULL;
  auto it=histmap1d.find(histname.Data());
  if(it==histmap1d.end()){
    hist=new TH1D(histname,"",1,0,1);
    hist->SetDirectory(NULL);
    histmap1d[histname.Data()]=hist;
  }else hist=it->second;

  hist->Fill(label,weight);
}
void HSAnalyzerCore::FillHist(TString histname,
                            Double_t value_x, Double_t value_y, Double_t value_z, Double_t value_u,
                            Double_t weight,
                            Int_t n_binx, Double_t x_min, Double_t x_max,
                            Int_t n_biny, Double_t y_min, Double_t y_max,
                            Int_t n_binz, Double_t z_min, Double_t z_max,
                            Int_t n_binu, Double_t u_min, Double_t u_max){

  TH1 *this_hist = NULL;
  auto histkey = string(histname);
  auto mapit = histmap1d.find(histkey);
  if(mapit != histmap1d.end()) this_hist=mapit->second;
  if( !this_hist ){
    this_hist = new TH4D(histname, "", n_binx, x_min, x_max, n_biny, y_min, y_max, n_binz, z_min, z_max, n_binu, u_min, u_max);
    this_hist->SetDirectory(NULL);
    histmap1d[histkey] = this_hist;
  }

  ((TH4D*)this_hist)->Fill(value_x, value_y, value_z, value_u, weight);

}

void HSAnalyzerCore::FillHist(TString histname,
                            Double_t value_x, Double_t value_y, Double_t value_z, Double_t value_u,
                            Double_t weight,
                            Int_t n_binx, const Double_t *xbins,
                            Int_t n_biny, const Double_t *ybins,
                            Int_t n_binz, const Double_t *zbins,
                            Int_t n_binu, const Double_t *ubins){

  TH1 *this_hist = NULL;
  auto histkey = string(histname);
  auto mapit = histmap1d.find(histkey);
  if(mapit != histmap1d.end()) this_hist=mapit->second;
  if( !this_hist ){
    this_hist = new TH4D(histname, "", n_binx, xbins, n_biny, ybins, n_binz, zbins, n_binu, ubins);
    this_hist->SetDirectory(NULL);
    histmap1d[histkey] = this_hist;
  }

  ((TH4D*)this_hist)->Fill(value_x, value_y, value_z, value_u, weight);

}

void HSAnalyzerCore::FillHist(TString histname,
                            Double_t value_x, Double_t value_y, Double_t value_z, Double_t value_u,
                            Double_t weight,
                            Int_t n_binx, const Double_t *xbins,
                            Int_t n_biny, const Double_t *ybins,
                            Int_t n_binz, const Double_t *zbins,
                            Int_t n_binu, Double_t u_min, Double_t u_max){

  TH1 *this_hist = NULL;
  auto histkey = string(histname);
  auto mapit = histmap1d.find(histkey);
  if(mapit != histmap1d.end()) this_hist=mapit->second;
  if( !this_hist ){
    TAxis uaxis(n_binu,u_min,u_max);
    vector<double> ubins={};
    for(int i=1;i<n_binu+2;i++) ubins.push_back(uaxis.GetBinLowEdge(i));
    this_hist = new TH4D(histname, "", n_binx, xbins, n_biny, ybins, n_binz, zbins, n_binu, &ubins[0]);
    this_hist->SetDirectory(NULL);
    histmap1d[histkey] = this_hist;
  }

  ((TH4D*)this_hist)->Fill(value_x, value_y, value_z, value_u, weight);

}

bool HSAnalyzerCore::IsExists(TString filepath){
  ifstream fcheck(filepath);
  return fcheck.good();
}
Gen HSAnalyzerCore::GetGenMatchedLepton(const Lepton& lep, const RVec<Gen>& gens){
  //==== find status 1 lepton
  int reco_PID = -999;
  if(lep.LeptonFlavour() == Lepton::ELECTRON) {
    reco_PID = 11;
  } else if(lep.LeptonFlavour() == Lepton::MUON) {
    reco_PID = 13;
  } else {
    cerr << "[AnalyzerCore::GetGenMatchedLepton] input lepton flavour not set" << endl;
    exit(EXIT_FAILURE);
  }

  float max_dR = 0.2;
  float min_dR = 0.1;
  Gen gen_closest;
  bool found_match = false;
  double distance=100000;
  for(unsigned int i=0; i<gens.size(); i++){
    const Gen &gen = gens.at(i);
    if( gen.Status() != 1 ) continue;
    if( abs( gen.PID() ) != reco_PID ) continue;
    if( gen.MotherIndex() < 0 ) continue; // reject ISR
    if( gen.DeltaR( lep ) > max_dR ) continue;
    double this_distance=pow(gen.DeltaR(lep)/0.005,2)+pow((lep.Pt()/gen.Pt()-1)/0.02,2);
    if(this_distance<distance){
      distance=this_distance;
      gen_closest = gen;
      found_match = true;
    }
  }
  if(!found_match){
    // Return a Gen with invalid index if no match found
    Gen dummy;
    //dummy.SetIndexPIDStatus(-1, 0, -1);
    return dummy;
  }
  return gen_closest;
}
