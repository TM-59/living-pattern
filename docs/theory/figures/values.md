# Measured values

Written by `make theory-figs` (tests/theory_figs.c); do not edit by hand.

Lotka-Volterra: alpha = 2/3, beta = 4/3, gamma = 1, delta = 1, dt = 0.002 unless stated.

| Figure | Point | Value |
|---|---|---|
| phase | amplitude 0.2500 | period 7.749944227, closes to 1.17e-14 |
| phase | amplitude 0.5000 | period 7.935528605, closes to 3.79e-15 |
| phase | amplitude 1.0000 | period 8.884730792, closes to 7.17e-13 |
| phase | amplitude 1.0986 | period 9.197967586, closes to 1.61e-12 |
| convergence | dt = 0.4000 | error at t = 10: 6.473e-04 |
| convergence | dt = 0.2000 | error at t = 10: 3.942e-05 |
| convergence | dt = 0.1000 | error at t = 10: 2.440e-06 |
| convergence | dt = 0.0500 | error at t = 10: 1.519e-07 |
| convergence | dt = 0.0250 | error at t = 10: 9.478e-09 |
| convergence | dt = 0.0125 | error at t = 10: 5.919e-10 |
| invariant | dt = 0.002, 20 periods (t = 170.02) | largest sampled |V - V(0)| / (V(0) - V*) = 1.588e-12 |
| invariant | dt = 0.004, 20 periods (t = 170.02) | largest sampled |V - V(0)| / (V(0) - V*) = 2.482e-11 |
| period | amplitude 0.10 | 7.703591162 (T0 = 7.695298981, ratio 1.001078) |
| period | amplitude 0.20 | 7.729649726 (T0 = 7.695298981, ratio 1.004464) |
| period | amplitude 0.30 | 7.775437861 (T0 = 7.695298981, ratio 1.010414) |
| period | amplitude 0.40 | 7.843204592 (T0 = 7.695298981, ratio 1.019220) |
| period | amplitude 0.50 | 7.935528605 (T0 = 7.695298981, ratio 1.031218) |
| period | amplitude 0.60 | 8.055365294 (T0 = 7.695298981, ratio 1.046790) |
| period | amplitude 0.70 | 8.206095029 (T0 = 7.695298981, ratio 1.066378) |
| period | amplitude 0.80 | 8.391569259 (T0 = 7.695298981, ratio 1.090480) |
| period | amplitude 0.90 | 8.616149302 (T0 = 7.695298981, ratio 1.119664) |
| period | amplitude 1.00 | 8.884730792 (T0 = 7.695298981, ratio 1.154566) |
| period | amplitude 1.10 | 9.202745296 (T0 = 7.695298981, ratio 1.195892) |
| period | amplitude 1.20 | 9.576130775 (T0 = 7.695298981, ratio 1.244413) |
| period | amplitude 1.30 | 10.011265896 (T0 = 7.695298981, ratio 1.300959) |
| period | amplitude 1.40 | 10.514871367 (T0 = 7.695298981, ratio 1.366402) |
| period | amplitude 1.50 | 11.093894654 (T0 = 7.695298981, ratio 1.441646) |
| time averages | start (3, 0.5), 3 periods | mean x 1.000000000000 (x* = 1.000000000000), mean y 0.500000000000 (y* = 0.500000000000) |
| sir | R0 = 0.50 | infected 0.000002000, final-size equation 0.000002000; peak i 0.000001000, theory 0.000001000 |
| sir | R0 = 0.75 | infected 0.000004000, final-size equation 0.000004000; peak i 0.000001000, theory 0.000001000 |
| sir | R0 = 1.00 | infected 0.001413547, final-size equation 0.001413547; peak i 0.000001000, theory 0.000001000 |
| sir | R0 = 1.25 | infected 0.371373138, final-size equation 0.371373138; peak i 0.021485959, theory 0.021485959 |
| sir | R0 = 1.50 | infected 0.582812759, final-size equation 0.582812759; peak i 0.063023928, theory 0.063023928 |
| sir | R0 = 1.75 | infected 0.712698664, final-size equation 0.712698664; peak i 0.108791550, theory 0.108791550 |
| sir | R0 = 2.00 | infected 0.796812472, final-size equation 0.796812472; peak i 0.153426910, theory 0.153426910 |
| sir | R0 = 2.25 | infected 0.853422641, final-size equation 0.853422641; peak i 0.195142571, theory 0.195142571 |
| sir | R0 = 2.50 | infected 0.892644900, final-size equation 0.892644900; peak i 0.233484107, theory 0.233484107 |
| sir | R0 = 2.75 | infected 0.920436657, final-size equation 0.920436657; peak i 0.268509123, theory 0.268509123 |
| sir | R0 = 3.00 | infected 0.940479863, final-size equation 0.940479863; peak i 0.300462904, theory 0.300462904 |
| sir | R0 = 3.25 | infected 0.955139856, final-size equation 0.955139856; peak i 0.329644924, theory 0.329644924 |
| sir | R0 = 3.50 | infected 0.965984800, final-size equation 0.965984800; peak i 0.356353723, theory 0.356353723 |
| sir | R0 = 3.75 | infected 0.974081740, final-size equation 0.974081740; peak i 0.380865376, theory 0.380865376 |
| sir | R0 = 4.00 | infected 0.980172620, final-size equation 0.980172620; peak i 0.403426660, theory 0.403426660 |
| sir | R0 = 4.25 | infected 0.984782784, final-size equation 0.984782784; peak i 0.424254593, theory 0.424254592 |
| sir | R0 = 4.50 | infected 0.988289925, final-size equation 0.988289925; peak i 0.443538579, theory 0.443538578 |
| sir | R0 = 4.75 | infected 0.990969109, final-size equation 0.990969109; peak i 0.461443450, theory 0.461443449 |
| logistic | N0 = 0.004 K, 0 <= t <= 15 | largest relative difference from the solution 5.25e-11 |
| logistic | N0 = 0.200 K, 0 <= t <= 15 | largest relative difference from the solution 2.25e-12 |
| logistic | N0 = 1.500 K, 0 <= t <= 15 | largest relative difference from the solution 1.21e-11 |
| logistic convergence | dt = 0.500000 | relative error at t = 5: 1.886e-05 |
| logistic convergence | dt = 0.250000 | relative error at t = 5: 1.239e-06 |
| logistic convergence | dt = 0.125000 | relative error at t = 5: 7.944e-08 |
| logistic convergence | dt = 0.062500 | relative error at t = 5: 5.028e-09 |
| logistic convergence | dt = 0.031250 | relative error at t = 5: 3.163e-10 |
| logistic convergence | dt = 0.015625 | relative error at t = 5: 1.983e-11 |
| logistic inflection | N0 = 0.004 K | t 7.882075552 (theory 7.882075566), N 124.999999 (K / 2 = 125.0), dN/dt 43.749999999 (r K / 4 = 43.75) |
| fisher fixation | 2N = 10, 400000 populations | 40069 fixed, share 0.100172 (1/2N = 0.100000, +0.36 standard errors); mean time 17.48 generations (diffusion 18.96) |
| fisher fixation | 2N = 20, 400000 populations | 20006 fixed, share 0.050015 (1/2N = 0.050000, +0.04 standard errors); mean time 37.25 generations (diffusion 38.98) |
| fisher fixation | 2N = 40, 400000 populations | 9977 fixed, share 0.024942 (1/2N = 0.025000, -0.23 standard errors); mean time 76.40 generations (diffusion 78.99) |
| fisher fixation | 2N = 60, 400000 populations | 6643 fixed, share 0.016608 (1/2N = 0.016667, -0.29 standard errors); mean time 116.80 generations (diffusion 118.99) |
| fisher fixation | 2N = 80, 400000 populations | 5109 fixed, share 0.012773 (1/2N = 0.012500, +1.55 standard errors); mean time 157.78 generations (diffusion 159.00) |
| fisher fixation | 2N = 100, 400000 populations | 4094 fixed, share 0.010235 (1/2N = 0.010000, +1.49 standard errors); mean time 195.94 generations (diffusion 199.00) |
| fisher heterozygosity | 2N = 20, t = 10 | 0.298940 (theory 0.299368) |
| fisher heterozygosity | 2N = 20, t = 20 | 0.179977 (theory 0.179243) |
| fisher heterozygosity | 2N = 20, t = 30 | 0.106886 (theory 0.107319) |
| fisher heterozygosity | 2N = 20, t = 40 | 0.063358 (theory 0.064256) |
| fisher heterozygosity | 2N = 20, t = 50 | 0.038014 (theory 0.038472) |
| fisher heterozygosity | 2N = 20, t = 60 | 0.022894 (theory 0.023035) |
| fisher heterozygosity | 2N = 20, t = 70 | 0.013866 (theory 0.013792) |
| fisher heterozygosity | 2N = 20, t = 80 | 0.008555 (theory 0.008258) |
| fisher heterozygosity | 2N = 20, t = 90 | 0.004886 (theory 0.004944) |
| fisher heterozygosity | 2N = 20, t = 100 | 0.003080 (theory 0.002960) |
| fisher heterozygosity | 2N = 40, t = 10 | 0.387591 (theory 0.388165) |
| fisher heterozygosity | 2N = 40, t = 20 | 0.300456 (theory 0.301344) |
| fisher heterozygosity | 2N = 40, t = 30 | 0.232914 (theory 0.233942) |
| fisher heterozygosity | 2N = 40, t = 40 | 0.180773 (theory 0.181616) |
| fisher heterozygosity | 2N = 40, t = 50 | 0.141057 (theory 0.140994) |
| fisher heterozygosity | 2N = 40, t = 60 | 0.109153 (theory 0.109458) |
| fisher heterozygosity | 2N = 40, t = 70 | 0.084803 (theory 0.084975) |
| fisher heterozygosity | 2N = 40, t = 80 | 0.065538 (theory 0.065969) |
| fisher heterozygosity | 2N = 40, t = 90 | 0.050576 (theory 0.051214) |
| fisher heterozygosity | 2N = 40, t = 100 | 0.039509 (theory 0.039759) |
| fisher heterozygosity | 2N = 100, t = 10 | 0.452367 (theory 0.452191) |
| fisher heterozygosity | 2N = 100, t = 20 | 0.409164 (theory 0.408953) |
| fisher heterozygosity | 2N = 100, t = 30 | 0.370342 (theory 0.369850) |
| fisher heterozygosity | 2N = 100, t = 40 | 0.335247 (theory 0.334486) |
| fisher heterozygosity | 2N = 100, t = 50 | 0.302859 (theory 0.302503) |
| fisher heterozygosity | 2N = 100, t = 60 | 0.273280 (theory 0.273578) |
| fisher heterozygosity | 2N = 100, t = 70 | 0.247673 (theory 0.247419) |
| fisher heterozygosity | 2N = 100, t = 80 | 0.224214 (theory 0.223762) |
| fisher heterozygosity | 2N = 100, t = 90 | 0.203096 (theory 0.202366) |
| fisher heterozygosity | 2N = 100, t = 100 | 0.183201 (theory 0.183016) |
| hh rest | u = 0 | m 0.052932, h 0.596121, n 0.317677; residual current -0.004224 uA/cm^2 |
| hh rest | after 200 ms | u = 0.003621 mV |
| hh response | 6 mV | peak 5.55 mV, undershoot 2.12 mV, peak to rest 3.048 ms |
| hh response | 7 mV | peak 102.13 mV, undershoot 11.16 mV, 20 mV to peak 0.626 ms, peak to rest 2.106 ms |
| hh response | 15 mV | peak 105.41 mV, undershoot 11.18 mV, 20 mV to peak 0.593 ms, peak to rest 2.207 ms |
| hh response | 90 mV | peak 108.54 mV, undershoot 11.23 mV, peak to rest 2.362 ms |
| hh threshold | bisected | 6.5021 mV; peak just above it (+0.01 mV) 97.57 mV, just below it (-0.01 mV) 8.58 mV |
| hh second shock | 90 mV at 5 ms | only decays |
| hh second shock | 90 mV at 6 ms | rises again, peak 77.01 mV |
| hh second shock | 90 mV at 8 ms | rises again, peak 97.91 mV |
| hh second shock | 90 mV rises again from | 5.17 ms after the first shock |
| fhn rest | a = 0.7, b = 0.8, I = 0 | v* = -1.199408035, w* = -0.624260044 |
| fhn branches | at w* | v2 = -0.786320973, v3 = 1.985729008; slope of the threshold in eps 2.835299 |
| fhn threshold | eps = 0.001 | v0 = -0.783533 (first order -0.783486) |
| fhn threshold | eps = 0.002 | v0 = -0.780831 (first order -0.780650) |
| fhn threshold | eps = 0.005 | v0 = -0.773142 (first order -0.772144) |
| fhn threshold | eps = 0.010 | v0 = -0.761374 (first order -0.757968) |
| fhn threshold | eps = 0.020 | v0 = -0.740405 (first order -0.729615) |
| fhn threshold | eps = 0.040 | v0 = -0.704387 (first order -0.672909) |
| fhn threshold | eps = 0.060 | v0 = -0.672839 (first order -0.616203) |
| fhn threshold | eps = 0.080 | v0 = -0.643943 (first order -0.559497) |
| fhn front | t = 10 | v = 0 at x = 19.4490 (predicted 19.4490, speed 0.963043) |
| fhn front | t = 20 | v = 0 at x = 29.0722 (predicted 29.0794, speed 0.963043) |
| fhn front | t = 30 | v = 0 at x = 38.6954 (predicted 38.7099, speed 0.963043) |
| fhn front | t = 40 | v = 0 at x = 48.3190 (predicted 48.3403, speed 0.963043) |
| fhn spiral | b = 0.5, t = 30 | excited share 0.1502 |
| fhn spiral | b = 0.5, t = 80 | excited share 0.2336 |
| fhn spiral | b = 0.5, t = 400 | excited share 0.2636 |
