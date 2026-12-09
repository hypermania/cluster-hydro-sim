#include "../src/plan_reproduction.hpp"

int main(int argc,char** argv) {try {
  if(argc!=9)throw std::invalid_argument(
    "usage: run_plan output model gamma dm_mass_ratio tidal_radius zones final_trh tolerance");
  PlanInitialParam p;
  p.model=std::stoll(argv[2]);p.gamma=std::stod(argv[3]);
  p.dm_ratio=std::stod(argv[4]);p.tidal_radius=std::stod(argv[5]);
  p.zones=std::stoll(argv[6]);
  if(p.dm_ratio<0 || p.tidal_radius<0)throw std::invalid_argument("negative mass ratio/radius");
  runPlan(argv[1],p,std::stod(argv[7]),std::stod(argv[8]));
  return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
