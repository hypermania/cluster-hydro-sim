// Bounded sample checks, including the three-body-only formation mode.
#include "../src/observer.hpp"
#include <numbers>
#include <stdexcept>

void checkMassRealignment() {
  ThreeFluidSim s;s.initSolver(32);
  // Different inner/outer extents and a trace component exercise both boundaries.
  for(int f=0;f<NF;++f) {
    const double scale=f==FD?1e-12:1.+f;
    for(int i=0;i<s.param.N;++i) {
      s.R[f][i]=(.01+.003*f)*std::pow(1000.+100*f,double(i)/(s.param.N-1));
      s.Menc[f][i]=scale*std::pow(s.R[f][i],1.7);
      const double lo=i?s.R[f][i-1]:0,prior=i?s.Menc[f][i-1]:0;
      s.Rho[f][i]=3*(s.Menc[f][i]-prior)/(std::pow(s.R[f][i],3)-std::pow(lo,3));
    }
  }
  const auto oldR=s.R,oldM=s.Menc;
  auto close=[](double a,double b) {
    if(!std::isfinite(a)||std::abs(a-b)>2e-12*std::abs(b))
      throw std::runtime_error("cumulative-mass realignment mismatch");
  };
  s.realign();s.sanityCheck();
  for(int f=0;f<NF;++f) {
    if(s.R[f][0]!=oldR[FS][0] || s.R[f].tail(1)[0]!=oldR[FD].tail(1)[0])
      throw std::runtime_error("realignment changed grid endpoints");
    if(s.Menc[f].tail(1)[0]!=oldM[f].tail(1)[0])
      throw std::runtime_error("realignment changed endpoint mass");
    double sum=0;
    for(int i=0;i<s.param.N;++i) {
      const double r=s.R[f][i],lo=i?s.R[f][i-1]:0;
      sum+=s.Rho[f][i]*(std::pow(r,3)-std::pow(lo,3))/3;
      close(sum,s.Menc[f][i]);
      if(r<=oldR[f][0])close(s.Menc[f][i],oldM[f][0]*std::pow(r/oldR[f][0],3));
      else if(r<=oldR[f][s.param.N-2])
        close(s.Menc[f][i],(f==FD?1e-12:1.+f)*std::pow(r,1.7));
    }
    close(sum,oldM[f].tail(1)[0]);
  }
  const auto alignedRho=s.Rho;
  for(int iteration=0;iteration<100;++iteration)s.realign();
  for(int f=0;f<NF;++f)for(int i=0;i<s.param.N;++i)close(s.Rho[f][i],alignedRho[f][i]);
  s.updateEnclosedMass();
  for(int f=0;f<NF;++f)close(s.Menc[f].tail(1)[0],oldM[f].tail(1)[0]);
  std::cout<<"cumulative-mass remap: power law, inner/outer boundaries, trace fluid, repeated identity passed\n";
}

void checkRoundoffShellMass() {
  ThreeFluidSim s;s.initSolver(8);
  for(int f=0;f<NF;++f) {
    const double scale=f==FD?1e-16:1.+f;
    s.R[f].setLinSpaced(8,1.,8.);
    for(int i=0;i<8;++i)
      s.Menc[f][i]=scale*(i<5?.1*(i+1):1.);
  }
  const auto original=s.Menc;
  // Several adjacent cumulative masses are equal, including the outer pair.
  for(int repeat=0;repeat<10;++repeat) {
    s.realign();s.sanityCheck();
    for(int f=0;f<NF;++f) {
      if(s.Menc[f][7]!=original[f][7])
        throw std::runtime_error("roundoff repair changed total mass");
      double integrated=0;
      for(int i=0;i<8;++i) {
        if(!(s.Rho[f][i]>0) || !(s.U[f][i]>0) ||
           (i && !(s.Menc[f][i]>s.Menc[f][i-1])))
          throw std::runtime_error("roundoff repair left an empty shell");
        const double lo=i?s.R[f][i-1]:0;
        integrated+=s.Rho[f][i]*(std::pow(s.R[f][i],3)-std::pow(lo,3))/3;
      }
      if(std::abs(integrated/original[f][7]-1)>2e-15)
        throw std::runtime_error("roundoff repair density integral lost mass");
    }
  }
  std::cout<<"roundoff shell-mass repair: positive shells and fixed total mass passed\n";
}

void checkFormationModes() {
  ThreeFluidSim initial;initial.initSolver(8);
  initial.param.ms=.1;initial.param.mb=.2;initial.param.md=.01;
  initial.Deltat=.01;
  for(int f=0;f<NF;++f) {
    initial.R[f].setLinSpaced(8,.1,2.);
    initial.Rho[f].setConstant(f==FS?2.:.3);
    initial.U[f].setConstant(f==FS?.5:.2);
    initial.P[f]=(2./3.)*initial.Rho[f].array()*initial.U[f].array();
  }
  initial.updateEnclosedMass();
  const auto& p=initial.param;
  double mass=0;for(int f=0;f<NF;++f)mass+=initial.Menc[f][p.N-1];
  const double log_lambda=std::log(GAMMA_LAMBDA*2*mass/(p.ms+p.md));
  const double rate3=0.0009373511756007407*(p.ms*4*std::numbers::pi)*8/
                    (log_lambda*std::pow(.5,4.5));
  const double capture=3.52e-6*std::pow(p.ms*4*std::numbers::pi,-2)*4/
                       (log_lambda*std::sqrt(.5));
  auto close=[](double actual,double expected) {
    if(!std::isfinite(actual) || std::abs(actual-expected)>2e-15+3e-12*std::abs(expected))
      throw std::runtime_error("formation rate or conserved state mismatch");
  };
  for(auto mode:{BINARY_FORMATION_MODE_2,BINARY_FORMATION_RODRIGUEZ}) {
    auto s=initial;s.param.binary_formation=mode;s.applyBinaryFormation();
    const double added=p.mb*initial.Deltat*(rate3+(mode==BINARY_FORMATION_MODE_2?capture:0));
    for(int j=0;j<p.N;++j) {
      close(s.Rho[FB][j]-.3,added);close(2-s.Rho[FS][j],added);
      close(s.U[FB][j],(.3*.2+added*.5)/(.3+added));
      close(s.Rho[FS][j]*s.U[FS][j]+s.Rho[FB][j]*s.U[FB][j],1.06);
      close(s.U[FS][j],.5);close(s.Rho[FD][j],.3);close(s.U[FD][j],.2);
      close(s.Menc[FS][j]+s.Menc[FB][j],initial.Menc[FS][j]+initial.Menc[FB][j]);
      for(int f=0;f<NF;++f) {
        close(s.P[f][j],(2./3.)*s.Rho[f][j]*s.U[f][j]);
        close(s.R[f][j],initial.R[f][j]);
      }
    }
  }
  std::cout<<"MODE_2 / RODRIGUEZ source and local conservation checks passed\n";
}

void setup(ThreeFluidSim& s,int mode) {
  auto& p=s.param;
  s.initSolver(mode<5?150:500);
  if(mode<5) {
    s.initCoeffsYiming();
    p.md=mode<3?p.ms:0.1*p.ms;
    if(mode<3)p.c2[FD]=p.c2[FS];
    s.initPlummerYiming(mode==0||mode==2?1.0:0.5,1e-10,
                        mode==0||mode==2?1e-10:1.0,1.0,1.0);
    if(mode==2||mode==4) {
      p.tidal_cutoff=1;p.tidal_radius=mode==2?10:2;
      p.tidal_cutoff_factor=mode==2?50:10;
    }
  } else {
    s.initPlummer(1,1e-10,1e-10,1,1);
    double mass=0;for(int f=0;f<NF;++f)mass+=s.Menc[f][p.N-1];
    p.ms=mass/1e6;p.mb=2*p.ms;p.md=1e-10*p.ms;
    s.initCoeffs(1e6,2,1e-10);
    if(mode>5)p.binary_formation=BINARY_FORMATION_MODE_2;
    if(mode==8)p.binary_formation=BINARY_FORMATION_RODRIGUEZ;
    if(mode==6)p.c4.fill(0);
  }
  p.maxSteps=mode==5?1000:100;
}

int main(){try {
  checkMassRealignment();
  checkRoundoffShellMass();
  checkFormationModes();
  for(int mode=0;mode<9;++mode) {
    ThreeFluidSim s;setup(s,mode);
    KeyValueObserver observer;s.evolve(observer);
    if(s.step!=s.param.maxSteps || observer.t_list.size()!=size_t(s.param.maxSteps+1))
      throw std::runtime_error("unexpected accepted history length");
    s.sanityCheck();
    for(int f=0;f<NF;++f) {
      if(observer.total_M[f].back()!=s.Menc[f][s.param.N-1])
        throw std::runtime_error("observer mass mismatch");
      double integrated=0;
      for(int i=0;i<s.param.N;++i) {
        const double lo=i?s.R[f][i-1]:0;
        integrated+=s.Rho[f][i]*(std::pow(s.R[f][i],3)-std::pow(lo,3))/3;
      }
      if(std::abs(integrated/s.Menc[f][s.param.N-1]-1)>2e-12)
        throw std::runtime_error("density integral disagrees with conserved mass");
    }
    if(s.param.tidal_cutoff==TIDAL_CUTOFF_OFF) {
      double before=0,after=0;
      for(int f=0;f<NF;++f) {
        before+=observer.total_M[f].front();after+=observer.total_M[f].back();
        if(s.param.binary_formation==BINARY_FORMATION_OFF &&
           std::abs(observer.total_M[f].back()/observer.total_M[f].front()-1)>2e-12)
          throw std::runtime_error("isolated evolution lost species mass");
      }
      if(std::abs(after/before-1)>2e-12)
        throw std::runtime_error("isolated evolution lost total mass");
    }
    std::cout<<"example="<<mode<<" steps="<<s.step<<" time="<<s.totalTime<<" passed=1\n";
  }
  return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
