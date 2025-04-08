#include "HSEvent.h"

HSEvent::HSEvent(){
}
HSEvent::~HSEvent(){
}
void HSEvent::SetChannel(TString ch){
  RVec<TString> availables={"el","ee","eE","Ee","EE","mu","mm","mM","Mm","MM","em","me","en","mn","ej","Ej","mj","Mj"};
  bool pass=false;
  for(const TString& avail:availables)
    if(ch==avail) pass=true;
  if(!pass){
    cout<<"[HSEvent::SetChannel] not available channel "<<ch<<endl;
    exit(EXIT_FAILURE);
  }
  channel=ch;
  SetLeptons();
}
void HSEvent::SetElectronKeys(TString elID,RVec<TString> trig){
  k.electronRECOSF="Electron_RECO";
  k.electronIDSF=elID;
  k.electronIDSF2="";
  k.triggerSF=trig;
}
void HSEvent::SetElectronKeys(TString elID,TString elID2,RVec<TString> trig){
  k.electronRECOSF="Electron_RECO";
  k.electronIDSF=elID;
  k.electronIDSF2=elID2;
  k.triggerSF=trig;
}
void HSEvent::SetMuonKeys(TString muID,TString muISO,RVec<TString> trig){
  k.muonIDSF=muID;
  k.muonISOSF=muISO;
  k.triggerSF=trig;
}
void HSEvent::SetLeptonPtCut(double l0pt,double l1pt){
  c.lepton0pt=l0pt;
  c.lepton1pt=l1pt;
}
void HSEvent::SetLeptons(){
  leptons={};
  lepton0=NULL; 
  lepton1=NULL;
  truth_lepton0=Gen();
  truth_lepton1=Gen();
  if(channel=="") return;
  unsigned int ie=0,iae=0,im=0,iam=0;
  int nc=channel.Length();
  for(int ic=0;ic<nc;ic++){
    char c=channel[ic];
    if(c=='e'||c=='l'){
      if(electrons.size()>ie){
	leptons.push_back(&electrons.at(ie));
	ie++;
      }else leptons.push_back(NULL);
    }else if(c=='m'||c=='u'){
      if(muons.size()>im){
	leptons.push_back(&muons.at(im));
	im++;
      }else leptons.push_back(NULL);
    }else if(c=='E'){
      if(aelectrons.size()>iae){
	leptons.push_back(&aelectrons.at(iae));
	iae++;
      }else leptons.push_back(NULL);
    }else if(c=='M'){
      if(amuons.size()>iam){
	leptons.push_back(&amuons.at(iam));
	iam++;
      }else leptons.push_back(NULL);
    }else if (c=='n'){
      //neutrino
    }else if (c=='j'){
      //jet
    }
  }
  //should not sort for em or me channel
  //std::sort(leptons.begin(),leptons.end(),PtComparingPtr);
  if(leptons.size()>0) lepton0=leptons.at(0);
  if(leptons.size()>1) lepton1=leptons.at(1);
  //if(lepton0) truth_lepton0=SMPGetGenMatchedLepton(*lepton0,gens);
  //if(lepton1) truth_lepton1=SMPGetGenMatchedLepton(*lepton1,gens);
  if(lepton0&&lepton1){
    if(lepton0->Charge()*lepton1->Charge()>0){
      if(!hprefix.Contains("ss_")) hprefix+="ss_";
    }else{
      if(hprefix.Contains("ss_")) hprefix.ReplaceAll("ss_","");
    }
  }
  //SetBjets();
}
// void HSEvent::SetBjets(){
//   bjets.clear();
//   for(const auto& jet:jets){
//     if(jet.GetUserFloat("isB")<0.5) continue;
//     if(!option.Contains("nobjetcleaning")){
//       if(lepton0&&jet.DeltaR(*lepton0)<0.4) continue;
//       if(lepton1&&jet.DeltaR(*lepton1)<0.4) continue;
//     }
//     bjets.push_back(jet);
//   }
// }
void HSEvent::SetGens(RVec<Gen> gs){
  gens=gs;
  SetLeptons();
}
void HSEvent::SetElectrons(RVec<Electron> els){
  electrons=els;
  SetLeptons();
}    
void HSEvent::SetMuons(RVec<Muon> mus){
  muons=mus;
  SetLeptons();
}    
void HSEvent::SetAElectrons(RVec<Electron> els){
  aelectrons=els;
  SetLeptons();
}    
void HSEvent::SetAMuons(RVec<Muon> mus){
  amuons=mus;
  SetLeptons();
}
