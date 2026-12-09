#include "../src/plan_december.hpp"

int main() {
  for(double dm:{0.,1.})for(int model=0;model<4;++model) {
    DecemberInitialParam p;p.zones=32;p.dm_ratio=dm;p.model=model;
    p.single_number=dm?1e6:1e8;p.primordial_number_fraction=dm?1e-4:1e-6;
    ThreeFluidSim s;auto u=initializePlan(s,p);
    auto close=[](double a,double b) {
      if(std::abs(a/b-1)>1e-12)throw std::runtime_error("December parameter mismatch");
    };
    const double ns=s.Menc[FS].tail(1)[0]/s.param.ms;
    const double nb=s.Menc[FB].tail(1)[0]/s.param.mb;
    close(ns,p.single_number);
    if(dm) {
      close(s.Menc[FD].tail(1)[0]/s.param.md,1e7);
      close(s.Menc[FD].tail(1)[0],s.Menc[FS].tail(1)[0]);
    }
    if(model==1)close(nb/(ns+nb),p.primordial_number_fraction);
    const double n=ns+nb+(dm?1e7:0);
    close(u.cmc_log,std::log(.01*n));
    const double crossing=std::sqrt(std::pow(u.half_mass_radius,3)/u.initial_mass);
    const double trh=.138*n/std::log(.01*n)*crossing;
    const double t0=1/(3*s.param.ms*u.reference_log);
    close(u.time_unit_over_trh,t0/trh);
  }
  for(int model=0;model<4;++model)for(double dm:{0.,1.})for(double rt:{0.,2.}) {
    PlanInitialParam p;p.zones=32;p.model=model;p.dm_ratio=dm;p.tidal_radius=rt;
    ThreeFluidSim s;auto u=initializePlan(s,p);
    auto require=[](bool ok){if(!ok)throw std::runtime_error("plan initialization mismatch");};
    const double stars=s.Menc[FS].tail(1)[0]+s.Menc[FB].tail(1)[0];
    require(std::abs(stars/s.param.ms/1e6-1)<1e-14);
    const double n=u.initial_mass/s.param.ms;
    require(std::abs(u.reference_log/std::log(GAMMA_LAMBDA*2*n/(1+s.param.md/s.param.ms))-1)<1e-14);
    require(std::abs(s.param.c2[FS]/(2*C2*std::log(p.gamma*n)/u.reference_log)-1)<1e-14);
    require(s.param.binary_formation==(model==3?BINARY_FORMATION_MODE_2:model==2?BINARY_FORMATION_RODRIGUEZ:0));
    require(s.param.tidal_cutoff==(rt>0?TIDAL_CUTOFF_MASS_SCALED:0));
    require(std::abs(s.Menc[FD].tail(1)[0]/stars-dm)<1e-12);
    if(model==1) {
      const double nb=s.Menc[FB].tail(1)[0]/s.param.mb;
      const double ns=s.Menc[FS].tail(1)[0]/s.param.ms;
      require(std::abs(nb/(nb+ns)/1e-6-1)<1e-12);
    }
    if(model!=0)require(std::abs(s.param.c4[FS*NF+FB]/(.123679/u.reference_log/3)-1)<1e-14);
    require(u.time_unit_over_trh>0);s.sanityCheck();
  }
  std::cout<<"plan initialization combinations passed\n";
}
