#include "../src/plan_december.hpp"
int main(int argc,char** argv) {try {
  if(argc!=12)throw std::invalid_argument(
    "usage: run_december output model gamma dm_ratio rt zones final_trh tolerance N_single primordial_fraction max_steps");
  DecemberInitialParam p;
  p.model=std::stoll(argv[2]);p.gamma=std::stod(argv[3]);p.dm_ratio=std::stod(argv[4]);
  p.tidal_radius=std::stod(argv[5]);p.zones=std::stoll(argv[6]);
  p.single_number=std::stod(argv[9]);p.primordial_number_fraction=std::stod(argv[10]);
  runPlan(argv[1],p,std::stod(argv[7]),std::stod(argv[8]),1e20,std::stoll(argv[11]));
  return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
