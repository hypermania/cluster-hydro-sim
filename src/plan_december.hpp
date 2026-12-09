#pragma once
#include "plan_reproduction.hpp"

// Counts initial single stars. Physical pc/Gyr conversion stays in Python.
struct DecemberInitialParam {
  long long zones=500,model=2;
  double single_number=1e8,gamma=.01;
  double dm_ratio=0,dm_particle_ratio=.1;
  double primordial_number_fraction=1e-6;
  double tidal_radius=0,tidal_drain_rate=50;
};
inline PlanObserverParam initializePlan(ThreeFluidSim& s,const DecemberInitialParam& p) {
  PlanInitialParam base;
  base.zones=p.zones;base.model=p.model;base.gamma=p.gamma;
  base.primordial_number_fraction=p.primordial_number_fraction;
  base.dm_particle_ratio=p.dm_particle_ratio;
  base.tidal_radius=p.tidal_radius;base.tidal_drain_rate=p.tidal_drain_rate;
  const double br=p.model==1?2*p.primordial_number_fraction/(1-p.primordial_number_fraction):base.binary_density_floor;
  base.stellar_number=p.single_number*(1+br);
  base.dm_ratio=p.dm_ratio/(1+br); // M_DM/M_single rather than M_DM/M_stellar.
  auto units=initializePlan(s,base);
  const double ms=s.Menc[FS][p.zones-1], mb=s.Menc[FB][p.zones-1];
  const double nd=p.dm_ratio>0?s.Menc[FD][p.zones-1]/s.param.md:0;
  const double number=ms/s.param.ms+mb/s.param.mb+nd;
  units.cmc_log=std::log(.01*number);
  units.time_unit_over_trh=std::sqrt(units.initial_mass)*units.cmc_log/
    (.414*s.param.ms*number*units.reference_log*std::pow(units.half_mass_radius,1.5));
  units.profile_times={0,.1,.5,1,2,3,4,5,7,9,11,14,17};
  units.density_snapshot_factor=2;
  return units;
}
