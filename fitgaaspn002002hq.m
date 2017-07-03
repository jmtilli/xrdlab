% import measurement
scan = HRXRDimport('gaaspn002002hq.x00');
theta = scan.theta';
meas = scan.meas';
lambda = scan.lambda;

% load material database
matZ = matdb;

GaAs = Zmat2mat(matZ.GaAs_002, lambda);
GaP = Zmat2mat(matZ.GaP_002, lambda);
GaN = Zmat2mat(matZ.GaN_cubic_002, lambda);

GaP_mixture1 = {1.0, GaP};
mixture1 = {0.34, GaAs; 0.66, GaP};
mixture2 = {0.34, GaAs; 0.66, GaN};

GaAsPN_mixture.first = mixture1;
GaAsPN_mixture.second = mixture2;
GaAsPN_mixture.x = 0; % will be replaced later with the value from p

GaP_mixture.first = GaP_mixture1;
GaP_mixture.second = GaP_mixture1;
GaP_mixture.x = 0; % will be replaced later with the value from p

mixtures{1} = GaAsPN_mixture;
mixtures{2} = GaP_mixture;

% mixing vector: the layer structure is
% 1 (GaAsPN)
% 2 (GaP substrate)
% layers with the same number are fitted simultaneously
mixing = [1,2];

% The layers adopt the crystal structure of substrate
% so they have the same in-plane lattice constant.
%
% layer materials are GaAsPN, GaAs
%
% could be also [GaP_xyspace, GaP_xyspace]
rel = [0, 1];
rel_min = [0, 1];
rel_max = [0, 1];

% no instrument convolution (in radians)
stddevrad = 0.0;

% layer thickness
d_min = [20e-9,0.0];
d = [30e-9,0.0];
d_max = [40e-9,0.0];

% composition
p_min = [0.0,0.0];
p = [0.01,0.0];
p_max = [0.1,0.0];

% normalization: full intensity in decibels
prodfactor_min = 30;
prodfactor = 50;
prodfactor_max = 70;

% systematic error in measurement angle (in radians)
thetaoffset_min = -0.05 * pi/180;
thetaoffset = 0;
thetaoffset_max = 0.05 * pi/180;

% sum term in decibels
% don't fit since background intensity is below photon counting noise
% in this measurement
sumterm_min = -100;
sumterm = -100;
sumterm_max = -100;

% should be 3..10 times the number of effective fitting parameters
% (in this case, 15 .. 50)
npop = 40;
niter = 120;

ctx = fitDE_initXRD(theta, meas, mixtures, lambda, stddevrad, rel_min, rel, rel_max, d_min, d, d_max, p_min, p, p_max, prodfactor_min, prodfactor, prodfactor_max, sumterm_min, sumterm, sumterm_max, thetaoffset_min, thetaoffset, thetaoffset_max, mixing, 'CovDE', npop);

for iter=1:niter
    ctx = fitDE(ctx);
    y = fitDE_best(ctx);
    bestfitness = fitDE_best_fitness(ctx);
    medianfitness = fitDE_median_fitness(ctx);
    iter,bestfitness, medianfitness
    prodfactor = fitDE_extract_prodfactor(y);
    sumterm = fitDE_extract_sumterm(y);
    thetaoffset = fitDE_extract_thetaoffset(y);
    d = fitDE_extract_d(y);
    x = fitDE_extract_x(y);
    rel = fitDE_extract_rel(y);

    prodfactor,sumterm,thetaoffset,x,d,rel

    simul = XRDindividuals(y, ctx.q);
    axis([theta(1), theta(end), log(scan.PhotonLevel*0.5), log(max(meas*2))]);
    plot(theta*180/pi, log(meas), theta*180/pi, log(simul));

    drawnow;
end

R = XRDindividuals(fitDE_best(ctx), ctx.q);

niter, bestfitness, medianfitness
prodfactor,sumterm,thetaoffset,x,d

results = [theta'*180/pi, R', meas'];
save -ascii gaaspn002002hq.txt results

pause;
