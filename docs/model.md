# Model and comparison

## Plummer initial conditions

For host mass `M` and scale radius `a`, the spherical model has:

```text
M(<r) = M*r^3/(r^2+a^2)^(3/2)
rho(r) = 3*M/(4*pi*a^3)*(1+r^2/a^2)^(-5/2)
r_half = 1.30477*a
```

Positions use the inverse radial CDF and isotropic directions. Speeds use rejection sampling of `q=v/v_escape`, with probability proportional to `q^2*(1-q^2)^(7/2)`. Velocity directions are isotropic. The paired simulation uses random seed 42.

The satellite is a single massive particle. Its initial position lies on the positive x axis, and its initial velocity points along positive y. Its speed is calculated from the host's analytic enclosed mass. The N-body host is a finite random realisation of that analytic distribution.

## Radius output

`sat_orbit.dat` records `step`, `time [s]` and `radius [cm]`. Radius is measured relative to the instantaneous mass-weighted centre of the host particles. `snapshots.dat` contains the position, velocity and an `origin` label for each particle. Label 1 identifies the host, and label 2 identifies the satellite.

The finite realisation's host centre can differ from the analytic origin. This matters when comparing the initial radius and interpreting small-particle examples.

## Chandrasekhar approximation

The comparison uses a local Maxwellian factor:

```text
F(X) = erf(X) - 2*X*exp(-X^2)/sqrt(pi)
X = v/(sqrt(2)*sigma)
a_df = 4*pi*G^2*M_sat*rho*ln(Lambda)*F(X)/v^2
```

It uses the analytic Plummer density and one-dimensional velocity dispersion, and takes `v` to be the circular speed. The torque changes `L(R)=M_sat*R*v_c(R)`, producing a one-dimensional radius equation. The code integrates that equation by midpoint RK2. The Coulomb logarithm can be constant or based on selected maximum and minimum impact-parameter prescriptions.

This is a comparison model with a circular-orbit closure. Its assumptions differ from the evolving finite N-body realisation. The curve should be interpreted alongside the initial conditions, actual orbit and numerical settings.

## English edition

The original numerical functions and configured physical values are retained. Long conversational comments were replaced with English mathematical descriptions. Output creation is exclusive, and the paired simulation's execution is behind a main guard so its functions can be imported without starting the original large run.
