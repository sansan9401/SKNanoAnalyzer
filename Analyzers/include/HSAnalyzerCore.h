#ifndef HSAnalyzerCore_h
#define HSAnalyzerCore_h

#include "TRegexp.h"
#include "AnalyzerCore.h"
#include "HSEvent.h"
#include "EfficiencyTool.h"

class HSAnalyzerCore : public AnalyzerCore {

public:  
  HSAnalyzerCore();
  ~HSAnalyzerCore();
  virtual void initializeAnalyzer();
  virtual void executeEvent();
  virtual void beginEvent();
  virtual void processEvent();
  virtual void testGenJpsi();
  virtual void testTemp();
  virtual void processHSEvent(HSEvent& ev);
  virtual HSEvent MakeHSEvent(TString channel, TString option="");
  virtual void EvalIDSF(HSEvent& ev);
  virtual void EvalTriggerSF(HSEvent& ev);
  virtual bool PassSelection(HSEvent& ev,bool cutflow=false);

  virtual void GetAFBGenParticles(const RVec<Gen>& gens,Gen& parton0,Gen& parton1,Gen& l0,Gen& l1,int mode);
  virtual void GetAFBLHEParticles(const RVec<LHE>& lhes,LHE& p0,LHE& p1,LHE& l0,LHE& l1,LHE& j0);
  virtual TString GetEraShort() const;
  virtual bool PassSLT(const Lepton* lep) const;

  bool IsDYSample,IsTTSample,IsTTLLSample;
  double reductionweight;
  Event _event;
  LHE lhe_p0,lhe_p1,lhe_l0,lhe_l1,lhe_j0;
  Gen gen_p0,gen_p1,gen_l0,gen_l1,gen_l0_dressed,gen_l1_dressed,gen_l0_bare,gen_l1_bare;
  RVec<Gen> gens;
  RVec<LHE> lhes;

  virtual void SetupEfficiency();
  virtual void DeleteEfficiency();
  virtual double GetLeptonTriggerSF(TString triggerSF_key,const RVec<Lepton*>& leps,int set,int mem,TString option="");
  //virutal double GetLeptonTriggerORSF(const Parameter& p,const RVec<Lepton*>& leps,int set,int mem,TString option="");
  //virtual double GetDileptonTriggerSF(TString SFhistkey0,TString SFhistkey1,TString DZSFhistkey,const RVec<Lepton*>& leps,int set,int mem,TString option="");
  EfficiencyTool *fEff=NULL;
  
  virtual void FillCutflow(TString histname,TString label,double weight);

  static bool IsExists(TString filepath);

  virtual Gen GetGenMatchedLepton(const Lepton& lep, const RVec<Gen>& gens);

  
};
#endif

