#include "SkimTree_MuonTnP.h"

SkimTree_MuonTnP::SkimTree_MuonTnP(){
}
SkimTree_MuonTnP::~SkimTree_MuonTnP(){
}
void SkimTree_MuonTnP::initializeAnalyzer(){
  HSAnalyzerCore::initializeAnalyzer();
  outfile->cd();

  newtree=new TTree("Events","Events");

  newtree->Branch("run",&RunNumber);
  newtree->Branch("event",&EventNumber);
  newtree->Branch("lumi",&luminosityBlock);
  if(!IsDATA){
    newtree->Branch("weight",&weight);
    newtree->Branch("PUweight",&PUweight);
    newtree->Branch("PUweight_up",&PUweight_up);
    newtree->Branch("PUweight_down",&PUweight_down);
    newtree->Branch("prefireweight",&prefireweight);
    newtree->Branch("prefireweight_up",&prefireweight_up);
    newtree->Branch("prefireweight_down",&prefireweight_down);
    newtree->Branch("zptweight",&zptweight);
    newtree->Branch("z0weight",&z0weight);
  }

  newtree->Branch("probe_isTracker",&probe_isTracker);
  newtree->Branch("probe_isGlobal",&probe_isGlobal);
  newtree->Branch("probe_isSA",&probe_isSA);
  newtree->Branch("probe_isSA_unique",&probe_isSA_unique);
  newtree->Branch("probe_isTight",&probe_isTight);
  newtree->Branch("probe_isMedium",&probe_isMedium);
  newtree->Branch("probe_isMedium2016a",&probe_isMedium2016a);
  newtree->Branch("probe_isLoose",&probe_isLoose);
  newtree->Branch("probe_TkIsoLoose",&probe_TkIsoLoose);
  newtree->Branch("probe_PFIsoTight",&probe_PFIsoTight);
  newtree->Branch("probe_IsoMu24",&probe_IsoMu24);
  newtree->Branch("probe_IsoMu27",&probe_IsoMu27);
  newtree->Branch("probe_Mu17Leg1",&probe_Mu17Leg1);
  newtree->Branch("probe_Mu8Leg2",&probe_Mu8Leg2);  

  newtree->Branch("probe_pt",&probe_pt);
  newtree->Branch("probe_pt_cor",&probe_pt_cor);
  newtree->Branch("probe_eta",&probe_eta);
  newtree->Branch("probe_phi",&probe_phi);
  newtree->Branch("probe_q",&probe_q);
  newtree->Branch("probe_rtkiso",&probe_rtkiso);

  newtree->Branch("tag_IsoMu24",&tag_IsoMu24);
  newtree->Branch("tag_IsoMu27",&tag_IsoMu27);
  newtree->Branch("tag_isTight",&tag_isTight);
  newtree->Branch("tag_isMedium",&tag_isMedium);
  newtree->Branch("tag_isMedium2016a",&tag_isMedium2016a);
  newtree->Branch("tag_isLoose",&tag_isLoose);
  newtree->Branch("tag_TkIsoLoose",&tag_TkIsoLoose);
  newtree->Branch("tag_PFIsoTight",&tag_PFIsoTight);

  newtree->Branch("tag_pt",&tag_pt);
  newtree->Branch("tag_pt_cor",&tag_pt_cor);
  newtree->Branch("tag_eta",&tag_eta);
  newtree->Branch("tag_phi",&tag_phi);
  newtree->Branch("tag_q",&tag_q);
  newtree->Branch("tag_rtkiso",&tag_rtkiso);
  
  newtree->Branch("pair_mass",&pair_mass);
  newtree->Branch("pair_mass_cor",&pair_mass_cor);
  newtree->Branch("pair_pt",&pair_pt);
  newtree->Branch("pair_pt_cor",&pair_pt_cor);
  newtree->Branch("pair_EMTF",&pair_EMTF);
  
  if(!IsDATA){
    newtree->Branch("pair_gen_matched",&pair_gen_matched);
    newtree->Branch("pair_gen_mass",&pair_gen_mass);  
    newtree->Branch("probe_gen_pt",&probe_gen_pt);
    newtree->Branch("probe_gen_eta",&probe_gen_eta);
    newtree->Branch("probe_gen_phi",&probe_gen_phi);
    newtree->Branch("probe_gen_dR",&probe_gen_dR);
    newtree->Branch("probe_gen_reldpt",&probe_gen_reldpt);
  }
  
}
void SkimTree_MuonTnP::processEvent(){
  if(!IsDATA||DataStream.Contains("SingleMuon")||DataStream.Contains(TRegexp("Muon[01]?"))){
    HSEvent ev=MakeHSEvent("mu");
    ev.triggers={"HLT_IsoMu24_v","HLT_IsoTkMu24_v","HLT_IsoMu27_v"};
    ev.SetMuonKeys("Default","Default",{"Default"});
    ev.SetMuons(GetAllMuons());
    processHSEvent(ev);
  }
}
void SkimTree_MuonTnP::processHSEvent(HSEvent& ev){
  if(!PassSelection(ev)) return;
  FillHists(ev);
}

bool SkimTree_MuonTnP::PassSelection(HSEvent& ev){
  //if(!PassMETFilter()) return false;
  return true;
}
void SkimTree_MuonTnP::FillHists(HSEvent& ev){
  map<Muon*,Gen*> genmatching;
  if(!IsDATA){
    for(Gen* gen:{&gen_l0_bare,&gen_l1_bare}){
      vector<Muon*> cands={};
      for(Muon& muon:ev.muons)
	if(gen->DeltaR(muon)<0.2) cands.push_back(&muon);
      double mindpt=1000.;
      Muon *matched=NULL;
      for(Muon* cand:cands){
	double dpt=fabs((cand->Pt()-gen->Pt())/gen->Pt());
	if(dpt<mindpt&&genmatching.find(cand)==genmatching.end()){
	  mindpt=dpt;
	  matched=cand;
	}
      }
      if(matched){
	genmatching[matched]=gen;
      }
    }

    weight=ev.w.lumiweight;
    PUweight=ev.w.PUweight;
    PUweight_up=ev.w.PUweight_up;
    PUweight_down=ev.w.PUweight_down;
    prefireweight=ev.w.prefireweight;
    prefireweight_up=ev.w.prefireweight_up;
    prefireweight_down=ev.w.prefireweight_down;
    zptweight=ev.w.zptweight;
    z0weight=ev.w.z0weight;
  }

  for(Muon& tag:ev.muons){
    for(Muon& probe:ev.muons){
      if(&tag==&probe) continue;
      if((tag+probe).M()<40) continue;

      probe_isTracker=probe.isTracker();
      probe_isGlobal=probe.isGlobal();
      probe_isSA=probe.isStandalone();
      probe_isSA_unique=probe_isSA;
      if(probe_isSA){
	for(Muon& dup:ev.muons){
	  if(&dup==&probe) continue;
	  if(!dup.isGlobal()) continue;
	  if(probe.DeltaR(dup)>0.2) continue;
	  if(fabs(probe.Pt()/dup.Pt()-1)>0.3) continue;
	  probe_isSA_unique=false;
	}
      }
	
      probe_isTight=probe.isPOGTightId();
      probe_isMedium=probe.isPOGMediumId();
      //probe_isMedium2016a=probe.isPOGMedium_hip();
      probe_isLoose=probe.isPOGLooseId();
      probe_TkIsoLoose=probe.PassID(Muon::MuonID::POG_TKISO_LOOSE);
      probe_PFIsoTight=probe.PassID(Muon::MuonID::POG_PFISO_TIGHT);
      probe_IsoMu24=PassSLT(&probe);
      //probe_IsoMu24=PassSLT1(&probe);
      //probe_IsoMu27=PassSLT2(&probe);
      //probe_Mu17Leg1=PassDLT1(&probe);
      //probe_Mu8Leg2=PassDLT2(&probe);
      //probe_pt=probe.MiniAODPt();
      probe_pt=probe.Pt();
      probe_pt_cor=probe.Pt();
      probe_eta=probe.Eta();
      probe_phi=probe.Phi();
      probe_q=probe.Charge();
      probe_rtkiso=probe.TkRelIso();
      
      tag_IsoMu24=PassSLT(&tag);
      //tag_IsoMu24=PassSLT1(&tag);
      //tag_IsoMu27=PassSLT2(&tag);
      if(!(tag_IsoMu24||tag_IsoMu27)) continue;
      tag_isTight=tag.isPOGTightId();
      tag_isMedium=tag.isPOGMediumId();
      //tag_isMedium2016a=tag.isPOGMedium_hip();
      tag_isLoose=tag.isPOGLooseId();
      tag_TkIsoLoose=tag.PassID(Muon::MuonID::POG_TKISO_LOOSE);
      tag_PFIsoTight=tag.PassID(Muon::MuonID::POG_PFISO_TIGHT);
      //tag_pt=tag.MiniAODPt();
      tag_pt=tag.Pt();
      tag_pt_cor=tag.Pt();
      tag_eta=tag.Eta();
      tag_phi=tag.Phi();
      tag_q=tag.Charge();
      tag_rtkiso=tag.TkRelIso();
	
      TLorentzVector pair_cor=tag+probe;
      //TLorentzVector pair=tag.MiniAODPt()/tag.Pt()*tag+probe.MiniAODPt()/probe.Pt()*probe;
      TLorentzVector pair=tag+probe;
      pair_mass=pair.M();
      pair_mass_cor=pair_cor.M();
      pair_pt=pair.Pt();
      pair_pt_cor=pair_cor.Pt();
      pair_EMTF=tag_eta*probe_eta > 0 && fabs(tag_eta) > 0.9 && fabs(probe_eta) > 0.9 && fabs(tag_phi-probe_phi) < 70/180.*3.141592;
      
      if(!IsDATA){
	Gen *probe_gen=NULL,*tag_gen=NULL;
	if(genmatching.find(&probe)!=genmatching.end())
	  probe_gen=genmatching[&probe];
	if(genmatching.find(&tag)!=genmatching.end())
	  tag_gen=genmatching[&tag];
	
	if(probe_gen){
	  probe_gen_pt=probe_gen->Pt();
	  probe_gen_eta=probe_gen->Eta();
	  probe_gen_phi=probe_gen->Phi();
	  probe_gen_dR=probe_gen->DeltaR(probe);
	  probe_gen_reldpt=(probe.Pt()-probe_gen->Pt())/probe_gen->Pt();
	}else{
	  probe_gen_pt=0.;
	  probe_gen_eta=0.;
	  probe_gen_phi=0.;
	  probe_gen_dR=0.;
	  probe_gen_reldpt=0.;
	}
	if(probe_gen&&tag_gen){
	  pair_gen_matched=true;
	  pair_gen_mass=(*probe_gen+*tag_gen).M();
	}else{
	  pair_gen_matched=false;
	  pair_gen_mass=0.;
	}
      }
      newtree->Fill();
    }
  }
}

void SkimTree_MuonTnP::WriteHist(){
  outfile->mkdir("muon");
  outfile->cd("muon");
  newtree->Write();
  outfile->cd();
}
