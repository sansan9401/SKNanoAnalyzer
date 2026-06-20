#ifndef Variation_h
#define Variation_h

class Variation{
  virtual TString ClassName()=0;
};
class VariationWeight: public Variation{
 public:
 VariationWeight(double w):weight(w){}
  double weight=1.;
  virtual TString ClassName(){return "VariationWeight";}
};
class VariationMuonMomentum: public Variation{
 public:
 VariationMuonMomentum(int s,int m):set(s),mem(m){}
  int set=0;
  int mem=0;
  virtual TString ClassName(){return "VariationMuonMomentum";}
};
class VariationElectronEnergy: public Variation{
 public:
 VariationElectronEnergy(int s,int m):set(s),mem(m){}
  int set=0;
  int mem=0;
  virtual TString ClassName(){return "VariationElectronEnergy";}
};
class VariationJES: public Variation{
 public:
 VariationJES(int d):direction(d){}
  int direction=0;
  virtual TString ClassName(){return "VariationJES";}
};
class VariationJER: public Variation{
 public:
 VariationJER(int d):direction(d){}
  int direction=0;
  virtual TString ClassName(){return "VariationJER";}
};
typedef std::map<TString,std::unique_ptr<Variation>> Variations;
#endif
