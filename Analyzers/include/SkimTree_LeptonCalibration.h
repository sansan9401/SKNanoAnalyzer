#ifndef SkimTree_LeptonCalibration_h
#define SkimTree_LeptonCalibration_h

#include "HSAnalyzerCore.h"

class SkimTree_LeptonCalibration : public HSAnalyzerCore {

public:
  virtual void processEvent();
  virtual void FillTree(HSEvent& ev);
  virtual void WriteHist();
  virtual void initializeAnalyzer();
  virtual TTree* MakeTree(TString treename);
  virtual void initializeVariables();

  SkimTree_LeptonCalibration();
  ~SkimTree_LeptonCalibration();

  map<TString,TTree*> newtrees;

  ULong64_t t_event;
  int t_event_run;
  int t_event_lumi;
  TString t_event_era;
  TString t_event_channel;
  TString t_event_hprefix;
  TString t_event_prefix;
  TString t_event_suffix;
  TString t_event_process_name;

  float t_lepton0_px;
  float t_lepton0_py;
  float t_lepton0_pz;
  float t_lepton0_e;
  int t_lepton0_charge;
  float t_lepton1_px;
  float t_lepton1_py;
  float t_lepton1_pz;
  float t_lepton1_e;
  int t_lepton1_charge;

  float t_gen_lepton0_bare_px;
  float t_gen_lepton0_bare_py;
  float t_gen_lepton0_bare_pz;
  float t_gen_lepton0_bare_e;
  float t_gen_lepton0_dressed_px;
  float t_gen_lepton0_dressed_py;
  float t_gen_lepton0_dressed_pz;
  float t_gen_lepton0_dressed_e;
  float t_gen_lepton0_px;
  float t_gen_lepton0_py;
  float t_gen_lepton0_pz;
  float t_gen_lepton0_e;
  int t_gen_lepton0_charge;
  float t_gen_lepton1_bare_px;
  float t_gen_lepton1_bare_py;
  float t_gen_lepton1_bare_pz;
  float t_gen_lepton1_bare_e;
  float t_gen_lepton1_dressed_px;
  float t_gen_lepton1_dressed_py;
  float t_gen_lepton1_dressed_pz;
  float t_gen_lepton1_dressed_e;
  float t_gen_lepton1_px;
  float t_gen_lepton1_py;
  float t_gen_lepton1_pz;
  float t_gen_lepton1_e;
  int t_gen_lepton1_charge;

  float t_weight;
  float t_weight_lumiweight;
  float t_weight_PUweight;
  float t_weight_PUweight_up;
  float t_weight_PUweight_down;
  float t_weight_prefireweight;
  float t_weight_prefireweight_up;
  float t_weight_prefireweight_down;
  float t_weight_z0weight;
  float t_weight_zptweight;
  float t_weight_zptweight_g;
  float t_weight_zptweight_gy;
  float t_weight_zptweight_gym;
  float t_weight_topptweight;
  float t_weight_weakweight;
  float t_weight_electronRECOSF;
  float t_weight_electronIDSF;
  float t_weight_muonTrackingSF;
  float t_weight_muonRECOSF;
  float t_weight_muonIDSF;
  float t_weight_muonISOSF;
  float t_weight_triggerSF;
  float t_weight_triggerSF_up;
  float t_weight_triggerSF_down;
  float t_weight_triggerSF_mode1;
  float t_weight_triggerSF_interpolation;
  float t_weight_CFSF;
  float t_weight_CFSF_up;
  float t_weight_CFSF_down;
  float t_weight_fakeTF;
  float t_weight_fakeTF_up;
  float t_weight_fakeTF_down;
  float t_weight_btagSF;
  float t_weight_btagSF_hup;
  float t_weight_btagSF_hdown;
  float t_weight_btagSF_lup;
  float t_weight_btagSF_ldown;
  float t_weight_btagSF_hcorr;
  float t_weight_btagSF_huncorr;
  float t_weight_btagSF_lcorr;
  float t_weight_btagSF_luncorr;
  float t_weight_bchargeSF;
  float t_weight_bchargeSF_s0m0;
  float t_weight_bchargeSF_s0m1;


};



#endif

