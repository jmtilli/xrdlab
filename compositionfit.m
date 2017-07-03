% This file contains a simple Poisson photon counting noise simulation.
% A theoretical XRD curve is calculated, photon counting noise is added
% to it 1000 times with different random number generator seeds and the
% optimal composition for each of the 1000 curves is determined. The
% optimal compositions are stored in a file. They may be plotted with
% the gnuplot script compositionfit.gpi.

alpha_0 = linspace(32,35,1001);
theta = alpha_0*pi/180;
lambda = 1.54056e-10;
stddevrad = 0.0;
prodfactor = 10^(53.0/10);
sumterm = 10^(-30.0/10);
thetaoffset = 0.0;

matZ = matdb;

GaAs = Zmat2mat(matZ.GaAs_004, lambda);
GaP = Zmat2mat(matZ.GaP_004, lambda);

GaAs_mixture = {1.0, GaAs};
GaP_mixture = {1.0, GaP};

GaP_mixture2.first = GaP_mixture;
GaP_mixture2.second = GaP_mixture;
GaP_mixture2.x = 0;

GaAsP_mixture2.first = GaAs_mixture;
GaAsP_mixture2.second = GaP_mixture;
GaAsP_mixture2.x = 0.5;

g_mixtures{1} = GaAsP_mixture2;
g_mixtures{2} = GaP_mixture2;

[GaP_suscdata,GaP_xyspace,GaP_zspace] = matsusc(GaP_mixture2, 0);
[GaAsP_suscdata,GaAsP_xyspace,GaAsP_zspace] = matsusc(GaAsP_mixture2, GaP_xyspace);

d = [30; 0]*1e-9;
zspace = [GaAsP_zspace; GaP_zspace];
suscdata = [GaAsP_suscdata; GaP_suscdata];

g_indices = [1,2,];
g_g.pnorm = 2;

g_d_min = [27e-9,0.0,];
%g_d = [3.0E-8,0.0,];
g_d = g_d_min;
g_d_max = [33e-9,0.0,];
g_p_min = [0.45,0.0,];
%g_p = [0.5,0.0,];
g_p = g_p_min;
g_p_max = [0.55,0.0,];
g_r_min = [0.0,0.0,];
g_r = [0.0,0.0,];
g_r_max = [0.0,0.0,];
g_prodfactor_min = 48.0;
%g_prodfactor = 53.0;
g_prodfactor = g_prodfactor_min;
g_prodfactor_max = 58.0;
g_thetaoffset_min = -0.05*pi/180;
%g_thetaoffset = 0.0;
g_thetaoffset = g_thetaoffset_min;
g_thetaoffset_max = 0.05*pi/180;
g_sumterm_min = -30.0;
g_sumterm = -30.0;
g_sumterm_max = -30.0;

errors = [];
format long
% 8.232 seconds per iteration => 2.29 hours for 1000 iterations
for k = 1:1000
  meas = XRDCurve(lambda, d, zspace, suscdata, theta, stddevrad, thetaoffset)*prodfactor + sumterm;
  meas = poissrnd(meas);
  g_ctx = fitDE_initXRD(theta, meas, g_mixtures, lambda, stddevrad, g_r_min, g_r, g_r_max, g_d_min, g_d, g_d_max, g_p_min, g_p, g_p_max, g_prodfactor_min, g_prodfactor, g_prodfactor_max, g_sumterm_min, g_sumterm, g_sumterm_max, g_thetaoffset_min, g_thetaoffset, g_thetaoffset_max, g_indices, 'DE', 40, @logfitnessfunction, g_g);
  for n = 1:100
    g_ctx = fitDE(g_ctx);
  end
  fitresults = fitDE_best(g_ctx);
  fitted_x = fitDE_extract_x(fitresults);
  if abs(fitted_x(1)/0.5-1) > 0.005
    fitted_x
    fitresults
  end
  errors = [errors; fitted_x(1)];
end
save -ascii compositionfit_errors.txt errors
