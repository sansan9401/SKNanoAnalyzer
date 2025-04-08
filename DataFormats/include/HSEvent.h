#ifndef HSEvent_h
#define HSEvent_h

#include <map>
#include "Muon.h"
#include "Electron.h"
#include "Gen.h"
#include "Jet.h"
#include "Weight.h"

class HSEvent{
 public:
  TString channel;
  TString prefix,hprefix,suffix,vsuffix;
  RVec<TString> triggers;
  RVec<Gen> gens;
  RVec<Jet> jets;
  //JetTagging::Parameters jtp;
  //RVec<Jet> bjets;
  RVec<Muon> muons;
  RVec<Electron> electrons;
  RVec<Muon> amuons;
  RVec<Electron> aelectrons;
  RVec<Lepton*> leptons;
  Lepton* lepton0=NULL;
  Lepton* lepton1=NULL;
  Gen truth_lepton0;
  Gen truth_lepton1;
  std::map<TString,double> doublemap;
  std::map<TString,int> intmap;
  //int variationbits=NominalWeight;
  Weight default_weight;
  Weight weight;
  int muonmomentum_set=0;
  int default_muonmomentum_set=0;
  int muonmomentum_mem=0;
  int default_muonmomentum_mem=0;
  int electronenergy_set=0;
  int default_electronenergy_set=0;
  int electronenergy_mem=0;
  int default_electronenergy_mem=0;
  int JES_direction=0;
  int default_JES_direction=0;
  int JER_direction=0;
  int default_JER_direction=0;

  TString option;
  struct Key{
    TString electronRECOSF,electronIDSF,electronIDSF2,muonTrackingSF,muonRECOSF,muonIDSF,muonISOSF,DZSF;
    RVec<TString> triggerSF;
  };
  struct Weights{
    Weight lumiweight;
    Weight PUweight,PUweight_up,PUweight_down;
    Weight prefireweight,prefireweight_up,prefireweight_down;
    Weight z0weight;
    Weight zptweight,zptweight_g,zptweight_gy,zptweight_gym;
    Weight topptweight;
    Weight weakweight;
    Weight electronRECOSF;
    RVec<RVec<Weight>> electronRECOSF_sys;
    Weight electronIDSF;
    RVec<RVec<Weight>> electronIDSF_sys;
    Weight muonTrackingSF;
    RVec<RVec<Weight>> muonTrackingSF_sys;
    Weight muonRECOSF;
    RVec<RVec<Weight>> muonRECOSF_sys;
    Weight muonIDSF;
    RVec<RVec<Weight>> muonIDSF_sys;
    Weight muonISOSF;
    RVec<RVec<Weight>> muonISOSF_sys;
    Weight triggerSF,triggerSF_up,triggerSF_down,triggerSF_mode1,triggerSF_interpolation;
    RVec<RVec<Weight>> triggerSF_sys;
    Weight CFSF,CFSF_up,CFSF_down;
    Weight fakeTF,fakeTF_up,fakeTF_down;
    Weight btagSF,btagSF_hup,btagSF_hdown,btagSF_lup,btagSF_ldown,btagSF_hcorr,btagSF_huncorr,btagSF_lcorr,btagSF_luncorr;
    Weight bchargeSF,bchargeSF_s0m0,bchargeSF_s0m1;
  };
  struct Cut{
    double lepton0pt=-1,lepton1pt=-1;
    double muon0pt=-1,muon1pt=-1;
    double electron0pt=-1,electron1pt=-1;
    double amuon0pt=-1,amuon1pt=-1;
    double aelectron0pt=-1,aelectron1pt=-1;
    double jetpt=40.;
    int nelectronmax=-1,nmuonmax=-1;
    int nleptonmin=2;
  };
  Key k;
  Weights w;
  Cut c;

  HSEvent();
  ~HSEvent();
  HSEvent Clone(){ HSEvent ev=*this; ev.SetLeptons(); return ev; }
  void SetChannel(TString ch);
  void SetElectronKeys(TString elID,RVec<TString> trig);
  void SetElectronKeys(TString elID,TString elID2,RVec<TString> trig);
  void SetMuonKeys(TString muID,TString muISO,RVec<TString> trig);
  void SetLeptonPtCut(double l0pt,double l1pt);
  void SetLeptons();
  //void SetBjets();
  void SetGens(RVec<Gen> gs);
  void SetElectrons(RVec<Electron> els);
  void SetMuons(RVec<Muon> mus);
  void SetAElectrons(RVec<Electron> els);
  void SetAMuons(RVec<Muon> mus);
};
#endif

