lambda = 1.54056e-10;
theta = linspace(32.5, 34.5, 1000)*pi/180;

% load material database
matZ = matdb;

% calculate material properties for the applied wavelength
GaAs = Zmat2mat(matZ.GaAs_004, lambda);
GaP = Zmat2mat(matZ.GaP_004, lambda);

% fixed mixtures
GaAs_mixture1 = {1.0, GaAs};
GaP_mixture1 = {1.0, GaP};

% variable mixtures
GaAsP_mixture2.first = GaAs_mixture1;
GaAsP_mixture2.second = GaP_mixture1;
GaAsP_mixture2.x = 0; % will be replaced later with the value from p

GaAs_mixture2.first = GaAs_mixture1;
GaAs_mixture2.second = GaAs_mixture1;
GaAs_mixture2.x = 0; % will be replaced later with the value from p

% layer materials
mixtures{1} = GaAsP_mixture2;
mixtures{2} = GaAs_mixture2;

% calculate GaAs_xyspace
[dummy,GaAs_xyspace,dummy] = matsusc(GaAs_mixture2, 0);

% mixing vector: the layer structure is
% 1 (GaAsP)
% 2 (GaAs substrate)
% layers with the same number are fitted simultaneously
mixing = [1,2];

% The layers adopt the crystal structure of substrate
% so they have the same in-plane lattice constant.
%
% layer materials are GaAsP, GaAs
%
% could be also [GaAs_xyspace, GaAs_xyspace]
rel = [0, 1];
rel_min = [0, 1];
rel_max = [0, 1];

% no instrument convolution (in radians)
stddevrad = 0;

% layer thickness
d_min = [20e-9,0.0];
d = [50e-9,0.0];
d_max = [100e-9,0.0];

%d_min = [54e-9,0.0];
%d = [54e-9,0.0];
%d_max = [54e-9,0.0];

% composition
p_min = [0.36,0.0];
p = [0.36,0.0];
p_max = [0.36,0.0];

%p_min = [0.36,0];
%p = [0.36,0];
%p_max = [0.36,0];

% normalization: full intensity in decibels
prodfactor_min = 54.5;
prodfactor = 54.5;
prodfactor_max = 54.5;

% systematic error in measurement angle (in radians)
thetaoffset_min = 4.5e-5;
thetaoffset = 4.5e-5;
thetaoffset_max = 4.5e-5;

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

% initialize fitting
ctx = fitDE_initXRD(theta, ones(size(theta)), mixtures, lambda, stddevrad, rel_min, rel, rel_max, d_min, d, d_max, p_min, p, p_max, prodfactor_min, prodfactor, prodfactor_max, sumterm_min, sumterm, sumterm_max, thetaoffset_min, thetaoffset, thetaoffset_max, mixing, 'CovDE', npop);

%d = (linspace(25,75,101)*1e-9)';
d = 50e-9;

om = ones(size(d));

a = time;
for n = 1:100
  R = XRDindividuals(makeXRDindividuals(om*prodfactor,om*sumterm,om*thetaoffset,om*d,om*0,om*0.36,om*0,om*0,om*0), ctx.q);
end
b = time;
(b-a)/100*1e3
plot(theta, log(R));
pause();
results = [theta'*180/pi,R'];
save -ascii gaasp.txt results
