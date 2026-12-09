// Read-only accepted-state observer and failure dump; uses the shared evolve().
#include "../src/plan_reproduction.hpp"

struct FailureObserver {
  std::array<Eigen::VectorXd,NF> radius,rho,u,pressure,mass;
  double time=0;
  long long step=0;
  void operator()(const ThreeFluidSim& s) {
    radius=s.R;rho=s.Rho;u=s.U;pressure=s.P;mass=s.Menc;
    time=s.totalTime;step=s.step;
  }
  void write(const std::string& path) const {
    std::ofstream out(path,std::ios::binary);
    out.exceptions(std::ios::failbit|std::ios::badbit);
    for(int i=0;i<radius[0].size();++i)for(int f=0;f<NF;++f) {
      const double row[]={radius[f][i],rho[f][i],u[f][i],pressure[f][i],mass[f][i]};
      out.write(reinterpret_cast<const char*>(row),sizeof(row));
    }
  }
};

int main(int argc,char**argv) {try {
  if(argc!=7)throw std::invalid_argument("usage: diagnose_plan output model dm_ratio rt tolerance final_trh");
  const std::string dir=std::string(argv[1])+"/";
  if(std::filesystem::exists(dir))throw std::invalid_argument("choose fresh output");
  PlanInitialParam p;p.model=std::stoll(argv[2]);p.dm_ratio=std::stod(argv[3]);p.tidal_radius=std::stod(argv[4]);
  ThreeFluidSim s;auto units=initializePlan(s,p);
  s.param.Deltat=1e-6;s.param.max_timestep=.01;s.param.u_change_tolerance=std::stod(argv[5]);
  s.param.maxTime=std::stod(argv[6])/units.time_unit_over_trh;
  s.param.StopDensity=1e20;s.param.maxSteps=10000000;
  std::filesystem::create_directories(dir+"initialization");
  std::filesystem::create_directories(dir+"observer");
  s.saveParams(dir);save_param_for_Mathematica(p,dir+"initialization/");
  save_param_for_Mathematica(units,dir+"observer/");
  FailureObserver last;
  try {s.evolve(last);}
  catch(const std::exception& e) {
    last.write(dir+"last_accepted.dat");
    FailureObserver failed;failed(s);failed.write(dir+"failed_partial.dat");
    std::ofstream report(dir+"diagnosis.txt");
    report<<std::setprecision(17)<<e.what()<<"\naccepted_step="<<last.step
      <<"\naccepted_time_trh="<<last.time*units.time_unit_over_trh<<"\nattempted_dt="<<s.Deltat<<'\n';
    for(int f=0;f<NF;++f)for(int j=0;j<s.param.N;++j) {
      if(!(std::isfinite(s.Rho[f][j])&&s.Rho[f][j]>0&&std::isfinite(s.U[f][j])&&s.U[f][j]>0&&std::isfinite(s.R[f][j]))) {
        report<<"bad f="<<f<<" j="<<j<<" r="<<s.R[f][j]<<" rho="<<s.Rho[f][j]<<" U="<<s.U[f][j]
          <<" M="<<s.Menc[f][j]<<" deltaM="<<(s.Menc[f][j]-(j?s.Menc[f][j-1]:0))
          <<" previous_rho="<<last.rho[f][j]<<'\n';
      }
    }
    std::cerr<<e.what()<<"; diagnostic snapshots saved\n";
    return 2;
  }
  last.write(dir+"last_accepted.dat");
  std::cout<<"completed time_trh="<<last.time*units.time_unit_over_trh<<'\n';
  return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
