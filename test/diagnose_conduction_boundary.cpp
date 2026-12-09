// Characterize the existing inner boundary; not a claim of time consistency.
#include "../src/three_fluid.hpp"
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main() {try {
  for(double dt:{0.,1e-12,1e-6}) {
    ThreeFluidSim s;s.initSolver(8);
    s.param.ms=1;s.param.mb=2;s.param.md=1;
    s.param.c1.fill(0);s.param.c2.fill(0);s.param.c4.fill(0);
    s.Deltat=dt;
    for(int f=0;f<NF;++f) {
      s.R[f].setLinSpaced(8,1.,8.);
      s.Rho[f].setOnes();s.U[f].setOnes();s.U[f][0]=4;
      s.P[f]=(2./3.)*s.Rho[f].array()*s.U[f].array();
    }
    s.previousU=s.U;
    s.solveConductionLAPACKE();
    const double change=s.conductionChange();
    for(int f=0;f<NF;++f)for(int i=0;i<8;++i)
      if(s.U[f][i]!=1)throw std::runtime_error("unexpected zero-source boundary solution");
    if(change!=.75)throw std::runtime_error("boundary reset not included in controller error");
    if(dt>0) {
      s.param.u_change_tolerance=1e-3;s.selectNextTimestep(dt,change);
      if(std::abs(s.Deltat/dt-(1e-3/.75))>1e-15)
        throw std::runtime_error("unexpected timestep response to boundary reset");
    }
    std::cout<<std::setprecision(17)<<"dt="<<dt<<" fractional_reset="<<change
             <<" inner_U="<<s.U[FS][0]<<" original_inner_U=4\n";
  }
  std::cout<<"Existing boundary resets U at zero timestep: diagnostic reproduced, not a physical validation.\n";
  return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
