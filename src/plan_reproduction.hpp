#pragma once
#include "three_fluid.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <algorithm>

struct PlanInitialParam {
  long long zones=500;
  long long model=2; // 0: no binaries; 1: primordial only; 2: three-body; 3: three-body + capture.
  double stellar_number=1e6;
  double gamma=.01;
  double dm_ratio=0,dm_particle_ratio=1e-10;
  double tidal_radius=0;
  double tidal_drain_rate=50;
  double primordial_number_fraction=1e-6;
  double binary_density_floor=1e-10; // Negligible initial binaries; avoids trace cancellation.
};
struct PlanObserverParam {
  double initial_mass=0,initial_stellar_mass=0,reference_log=0,cmc_log=0,time_unit_over_trh=0;
  double virial_radius=16/(3*std::numbers::pi);
  double half_mass_radius=1/std::sqrt(std::pow(2.,2./3.)-1);
  std::array<double,13> profile_times={0,.1,1,5,10,15,17,20,30,50,100,150,170};
  long long history_stride=20;
  double density_snapshot_factor=0; // Zero disables density-triggered profiles.
};
inline PlanObserverParam initializePlan(ThreeFluidSim& s,const PlanInitialParam& p) {
  if(p.zones<8 || p.model<0 || p.model>3 || p.stellar_number<=1000 ||
     !std::isfinite(p.gamma) || p.gamma*p.stellar_number<=2 ||
     p.primordial_number_fraction<=0 || p.primordial_number_fraction>=1 ||
     !std::isfinite(p.binary_density_floor) || p.binary_density_floor<=0 ||
     !std::isfinite(p.dm_ratio) || p.dm_ratio<0 ||
     !std::isfinite(p.dm_particle_ratio) || p.dm_particle_ratio<=0 ||
     !std::isfinite(p.tidal_radius) || p.tidal_radius<0 ||
     !std::isfinite(p.tidal_drain_rate) || p.tidal_drain_rate<0)
    throw std::invalid_argument("invalid Plan initialization");
  const double binary_ratio=p.model==1?2*p.primordial_number_fraction/(1-p.primordial_number_fraction):p.binary_density_floor;
  const double trace=p.dm_ratio>0?p.dm_ratio*(1+binary_ratio):1e-16;
  s.initSolver(p.zones);
  s.initPlummer(1/(1+binary_ratio+trace),binary_ratio,trace,1,1);
  PlanObserverParam u;
  for(int f=0;f<NF;++f)u.initial_mass+=s.Menc[f][p.zones-1];
  u.initial_stellar_mass=s.Menc[FS][p.zones-1]+s.Menc[FB][p.zones-1];
  // N_star counts stellar constituents, including the two in each binary.
  s.param.ms=u.initial_stellar_mass/p.stellar_number;
  // An absent component is a stellar-mass tracer, as in the earlier isolated
  // Rodriguez setup; do not evolve a negligible-mass hot DM halo in that case.
  const double dm_particle_ratio=p.dm_ratio>0?p.dm_particle_ratio:1.;
  s.param.mb=2*s.param.ms;s.param.md=dm_particle_ratio*s.param.ms;
  const double number=u.initial_mass/s.param.ms;
  s.initCoeffs(number,2,dm_particle_ratio);
  u.reference_log=std::log(GAMMA_LAMBDA*2*number/(1+dm_particle_ratio));
  u.cmc_log=std::log(.01*p.stellar_number); // Same published plotting clock in every scan.
  const double ratio[NF]={1,2,dm_particle_ratio};
  for(int f=0;f<NF;++f) {
    s.param.c2[f]=2*C2*ratio[f]*std::log(p.gamma*number/ratio[f])/u.reference_log;
    for(int j=0;j<NF;++j)
      s.param.c1[f*NF+j]=f==j?0:C1*std::log(2*p.gamma*number/(ratio[f]+ratio[j]))/u.reference_log;
  }
  // Hard-encounter heating has no physical Coulomb log: keep its normalization
  // to fixed stock t0, not to gamma used for weak relaxation.
  if(p.model==0)s.param.c4.fill(0);
  s.param.binary_formation=p.model==3?BINARY_FORMATION_MODE_2:p.model==2?BINARY_FORMATION_RODRIGUEZ:BINARY_FORMATION_OFF;
  s.param.tidal_cutoff=p.tidal_radius>0?TIDAL_CUTOFF_MASS_SCALED:TIDAL_CUTOFF_OFF;
  s.param.tidal_radius=p.tidal_radius>0?p.tidal_radius:10;
  s.param.tidal_cutoff_factor=p.tidal_drain_rate;
  u.time_unit_over_trh=u.cmc_log/u.reference_log/
    (.414*std::sqrt(u.initial_stellar_mass)*std::pow(u.half_mass_radius,1.5));
  return u;
}
struct PlanObserver {
  PlanObserverParam param;
  std::ofstream history;
  std::ofstream rates,profile_times,components;
  std::string directory;
  int next_profile=0;
  int next_density_profile=0;
  double next_profile_density=0;
  double prior_time=0;
  double first_core_time=-1;
  std::array<double,NF> lost_mass{},previous_sink_rate{},previous_mass{},initial_component_mass{};
  double actual_births=0;
  long long last_written_step=-1;
  static constexpr std::array<double,7> fractions={.0001,.001,.01,.1,.5,.9,.99};
  explicit PlanObserver(const PlanObserverParam& p,const std::string& dir):
    param(p),history(dir+"history.dat",std::ios::binary),
    rates(dir+"rates.dat",std::ios::binary),profile_times(dir+"profile_times.dat",std::ios::binary),
    components(dir+"components.dat",std::ios::binary),directory(dir) {
    history.exceptions(std::ios::failbit|std::ios::badbit);
    rates.exceptions(std::ios::failbit|std::ios::badbit);
    profile_times.exceptions(std::ios::failbit|std::ios::badbit);
    components.exceptions(std::ios::failbit|std::ios::badbit);
  }
  void operator()(const ThreeFluidSim& s) {observe(s,false);}
  void saveProfile(const ThreeFluidSim& s,const std::string& filename) const {
    std::ofstream profile(directory+filename,std::ios::binary);
    profile.exceptions(std::ios::failbit|std::ios::badbit);
    for(int i=0;i<s.param.N;++i) {
      const double values[]={s.R[FS][i],s.Rho[FS][i],s.Rho[FB][i],s.U[FS][i],s.U[FB][i],
                             s.Menc[FS][i]+s.Menc[FB][i],s.Rho[FD][i],s.U[FD][i],s.Menc[FD][i]};
      profile.write(reinterpret_cast<const char*>(values),sizeof(values));
    }
  }
  void observe(const ThreeFluidSim& s,bool force_write) {
    double ms=s.Menc[FS][s.param.N-1],mb=s.Menc[FB][s.param.N-1];
    double mass=ms+mb+s.Menc[FD][s.param.N-1],kinetic=0,potential=0,enclosed=0;
    double weight=0,rweight=0,number_rate=0;
    const double elapsed=s.totalTime-prior_time;
    const double rt=s.param.tidal_cutoff==TIDAL_CUTOFF_OFF?0:
      s.param.tidal_radius*std::cbrt(mass/param.initial_mass);
    if(s.step==0)for(int f=0;f<NF;++f)
      initial_component_mass[f]=s.Menc[f][s.param.N-1];
    if(elapsed>0) {
      for(int f=0;f<NF;++f)lost_mass[f]+=elapsed*previous_sink_rate[f];
      // Conduction leaves rho unchanged; tidal removal precedes formation.
      // The binary mass budget therefore measures accepted births without
      // confusing escaped binaries with formation. Residual remap error is
      // exposed by total and dark-matter mass budgets in components.dat.
      if(s.param.binary_formation!=BINARY_FORMATION_OFF)
        actual_births+=(mb-previous_mass[FB]+elapsed*previous_sink_rate[FB])/s.param.mb;
    }
    previous_sink_rate.fill(0);
    for(int f=0;f<NF;++f) {
      previous_mass[f]=s.Menc[f][s.param.N-1];
      if(rt>0)for(int i=1;i<s.param.N;++i) {
        const double lo=s.R[f][i-1],hi=s.R[f][i];
        const double outside=std::clamp((hi-rt)/(hi-lo),0.,1.);
        previous_sink_rate[f]+=s.param.tidal_cutoff_factor*outside*s.Rho[f][i]*
          (hi*hi*hi-lo*lo*lo)/3;
      }
    }
    // Budgets need every accepted step, whereas expensive spatial diagnostics
    // and disk records are sampled. Final accepted state is always retained.
    prior_time=s.totalTime;
    const bool due_profile=next_profile<int(param.profile_times.size()) &&
      s.totalTime*param.time_unit_over_trh>=param.profile_times[next_profile];
    const bool due_density=param.density_snapshot_factor>1 && s.Rho[FS][0]>=next_profile_density;
    if(!force_write && s.step%param.history_stride!=0 && !due_profile && !due_density)return;
    if(last_written_step==s.step)return;
    last_written_step=s.step;
    const double rate_factor=.0009373511756007407*4*std::numbers::pi*s.param.ms/
      std::log(GAMMA_LAMBDA*2*mass/(s.param.ms+s.param.md));
    for(int i=0;i<s.param.N;++i) {
      const double lo=i?s.R[FS][i-1]:0,hi=s.R[FS][i],vol=(hi*hi*hi-lo*lo*lo)/3;
      const double rho=s.Rho[FS][i]+s.Rho[FB][i];
      // Passive diagnostic of the stock three-body source, even in the off control.
      number_rate+=rate_factor*std::pow(s.Rho[FS][i],3)/std::pow(s.U[FS][i],4.5)*vol;
      const double n=s.Rho[FS][i]/s.param.ms+s.Rho[FB][i]/s.param.mb;
      weight+=rho*n*vol;rweight+=rho*n*(std::pow(hi,4)-std::pow(lo,4))/4;
      double totalrho=0;
      for(int f=0;f<NF;++f) {totalrho+=s.Rho[f][i];kinetic+=s.Rho[f][i]*s.U[f][i]*vol;}
      potential-=totalrho*((enclosed-totalrho*lo*lo*lo/3)*(hi*hi-lo*lo)/2+
                          totalrho*(std::pow(hi,5)-std::pow(lo,5))/15);
      enclosed+=totalrho*vol;
    }
    const double rc=rweight/weight;
    double nc=0;
    for(int i=0;i<s.param.N;++i) {
      const double lo=i?s.R[FS][i-1]:0,hi=std::min(rc,s.R[FS][i]);
      if(hi<=lo)break;
      nc+=(s.Rho[FS][i]/s.param.ms+s.Rho[FB][i]/s.param.mb)*(hi*hi*hi-lo*lo*lo)/3;
    }
    std::array<double,27> row{};
    row[0]=s.totalTime;row[1]=s.totalTime*param.time_unit_over_trh;
    row[2]=mass;row[3]=mb/s.param.mb;row[4]=s.Rho[FS][0];row[5]=s.U[FS][0];
    row[6]=rc;row[7]=nc;row[8]=std::sqrt(6*s.U[FS][0]/s.Rho[FS][0]);
    row[9]=kinetic;row[10]=potential;row[11]=s.Deltat;row[12]=ms+mb;
    for(int kind=0;kind<2;++kind)for(int k=0;k<7;++k) {
      const double target=fractions[k]*(kind==0?param.initial_stellar_mass:ms+mb);
      double prior=0;
      row[13+7*kind+k]=std::numeric_limits<double>::quiet_NaN();
      for(int i=0;i<s.param.N;++i) {
        const double current=s.Menc[FS][i]+s.Menc[FB][i];
        if(current>=target) {
          const double lo=i?s.R[FS][i-1]:0;
          row[13+7*kind+k]=std::cbrt(lo*lo*lo+3*(target-prior)/(s.Rho[FS][i]+s.Rho[FB][i]))/param.virial_radius;
          break;
        }
        prior=current;
      }
    }
    history.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    const double rate_row[]={s.totalTime,number_rate,actual_births};
    rates.write(reinterpret_cast<const char*>(rate_row),sizeof(rate_row));
    // time, M_s/b/d, rho_s/b/d(0), U_s/b/d(0), escaped M_s/b/d,
    // accepted births, current r_J, total-mass budget residual, DM residual.
    std::array<double,17> comp{};comp[0]=s.totalTime;
    double mass_error=0;
    for(int f=0;f<NF;++f) {
      comp[1+f]=previous_mass[f];comp[4+f]=s.Rho[f][0];comp[7+f]=s.U[f][0];
      comp[10+f]=lost_mass[f];
      mass_error+=previous_mass[f]+lost_mass[f]-initial_component_mass[f];
    }
    comp[13]=actual_births;comp[14]=rt;comp[15]=mass_error;
    comp[16]=previous_mass[FD]+lost_mass[FD]-initial_component_mass[FD];
    components.write(reinterpret_cast<const char*>(comp.data()),sizeof(comp));
    if(due_density) {
      saveProfile(s,"density_profile"+std::to_string(next_density_profile)+".dat");
      std::ofstream meta(directory+"density_profile_times.dat",std::ios::binary|std::ios::app);
      meta.exceptions(std::ios::failbit|std::ios::badbit);
      const double values[]={double(next_density_profile++),s.totalTime,row[1],s.Rho[FS][0]};
      meta.write(reinterpret_cast<const char*>(values),sizeof(values));
      next_profile_density=s.Rho[FS][0]*param.density_snapshot_factor;
    }
    while(next_profile<int(param.profile_times.size()) && row[1]>=param.profile_times[next_profile]) {
      saveProfile(s,"profile"+std::to_string(next_profile)+".dat");
      const double meta[]={double(next_profile),s.totalTime,row[1]};
      profile_times.write(reinterpret_cast<const char*>(meta),sizeof(meta));
      ++next_profile;
    }
    if(nc<1000 && first_core_time<0)first_core_time=row[1];
    if(s.step%2000==0) {
      history.flush();rates.flush();components.flush();profile_times.flush();
      std::cout<<"Plan step="<<s.step<<" tau="<<row[1]<<" rho="<<row[4]
               <<" Nbin="<<row[3]<<" Ncore="<<nc<<" M/Mi="<<mass/param.initial_mass<<std::endl;
    }
  }
  void finish(const std::string& dir,const ThreeFluidSim& s,const std::string& status) {
    // A thrown operator may leave an invalid partial state; never observe it.
    if(status.rfind("failed:",0)!=0)observe(s,true);
    history.flush();rates.flush();components.flush();profile_times.flush();std::ofstream out(dir+"status.txt");
    out<<std::setprecision(17)<<status<<"\nsteps="<<s.step<<"\ntime_trh="
       <<s.totalTime*param.time_unit_over_trh<<"\nfirst_core_time_trh="<<first_core_time<<'\n';
  }
};
template<class InitialParam>
inline void runPlan(const std::string& directory,const InitialParam& initial,
                         double final_trh=17,double tolerance=1e-3,double stop_density=1e20,
                         long long max_steps=1000000) {
  if(std::filesystem::exists(directory)||final_trh<=0||tolerance<=0 ||
     !std::isfinite(stop_density) || stop_density<=1)
    throw std::invalid_argument("choose fresh output and positive evolution controls");
  ThreeFluidSim s;
  auto units=initializePlan(s,initial);
  s.param.Deltat=1e-6;s.param.max_timestep=.01;s.param.u_change_tolerance=tolerance;
  s.param.maxTime=final_trh/units.time_unit_over_trh;
  s.param.StopDensity=stop_density;s.param.maxSteps=max_steps;
  const std::string dir=directory+"/";
  std::filesystem::create_directories(dir+"initialization");
  std::filesystem::create_directories(dir+"observer");
  s.saveParams(dir);save_param_for_Mathematica(initial,dir+"initialization/");
  save_param_for_Mathematica(units,dir+"observer/");
  PlanObserver observer(units,dir);
  try {s.evolve(observer);}
  catch(const std::exception& e) {observer.finish(dir,s,std::string("failed: ")+e.what());throw;}
  observer.finish(dir,s,s.centralDensity()>s.param.StopDensity?"density_limit":
                         s.totalTime>=s.param.maxTime?"final_time":"step_limit");
}
