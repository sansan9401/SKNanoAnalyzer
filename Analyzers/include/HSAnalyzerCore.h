#ifndef HSAnalyzerCore_h
#define HSAnalyzerCore_h

#include "TRegexp.h"
#include "AnalyzerCore.h"
#include "HSEvent.h"
#include "Variation.h"
#include "EfficiencyTool.h"
#include "TH4D.h"
#include "ZptCorrection.h"
#include "RoccoR.h"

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
  virtual Variations MakeVariations(const HSEvent& ev);
  virtual void Apply(HSEvent& p,TString vsuf,unique_ptr<Variation>& v);
  virtual void FillHists(HSEvent& ev);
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

  // ZptWeight
  virtual void SetupZptWeight();
  virtual void DeleteZptWeight();
  ZptCorrection* fZptCorrection=NULL;

  // RoccoR
  virtual void SetupRoccoR();
  virtual double MuonMomentumCorrection(const Muon& muon,int set=0,int member=0);
  virtual RVec<Muon> MuonMomentumCorrection(const RVec<Muon>& muons,int set=0,int member=0,bool sort=true);
  RoccoR* roc=NULL;

  virtual void AddVariationWeight(Variations& v,TString suffix,double weight);
  virtual void AddVariationMuonMomentum(Variations& v,TString suffix,int set,int mem);
  virtual void AddVariationElectronEnergy(Variations& v,TString suffix,int set,int mem);
  virtual void AddVariationJES(Variations& v,TString suffix,int direction);
  virtual void AddVariationJER(Variations& v,TString suffix,int direction);
  
  virtual void FillCutflow(TString histname,TString label,double weight);
  using AnalyzerCore::FillHist;
  virtual void FillHist(TString histname,
                Double_t value_x, Double_t value_y, Double_t value_z, Double_t value_u,
                Double_t weight,
                Int_t n_binx, Double_t x_min, Double_t x_max,
                Int_t n_biny, Double_t y_min, Double_t y_max,
                Int_t n_binz, Double_t z_min, Double_t z_max,
                Int_t n_binu, Double_t u_min, Double_t u_max);
  virtual void FillHist(TString histname,
                Double_t value_x, Double_t value_y, Double_t value_z, Double_t value_u,
                Double_t weight,
                Int_t n_binx, const Double_t *xbins,
                Int_t n_biny, const Double_t *ybins,
                Int_t n_binz, const Double_t *zbins,
                Int_t n_binu, const Double_t *ubins);
  virtual void FillHist(TString histname,
                Double_t value_x, Double_t value_y, Double_t value_z, Double_t value_u,
                Double_t weight,
                Int_t n_binx, const Double_t *xbins,
                Int_t n_biny, const Double_t *ybins,
                Int_t n_binz, const Double_t *zbins,
                Int_t n_binu, Double_t u_min, Double_t u_max);

  static bool IsExists(TString filepath);

  virtual Gen GetGenMatchedLepton(const Lepton& lep, const RVec<Gen>& gens);

  
};
#endif

