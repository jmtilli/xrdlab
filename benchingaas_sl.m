lambda = 1.54056e-10;
theta = linspace(32, 34, 1000)*pi/180;

% load material database
matZ = matdb;

% calculate material properties for the applied wavelength
GaAs = Zmat2mat(matZ.GaAs_004, lambda);
InAs = Zmat2mat(matZ.InAs_004, lambda);

% fixed mixtures
GaAs_mixture1 = {1.0, GaAs};
InAs_mixture1 = {1.0, InAs};

% variable mixtures
InGaAs_mixture2.first = GaAs_mixture1;
InGaAs_mixture2.second = InAs_mixture1;
InGaAs_mixture2.x = 0; % will be replaced later with the value from p

GaAs_mixture2.first = GaAs_mixture1;
GaAs_mixture2.second = GaAs_mixture1;
GaAs_mixture2.x = 0; % will be replaced later with the value from p

% layer materials
mixtures{1} = GaAs_mixture2;
mixtures{2} = InGaAs_mixture2;
mixtures{3} = GaAs_mixture2;
mixtures{4} = InGaAs_mixture2;
mixtures{5} = GaAs_mixture2;
mixtures{6} = InGaAs_mixture2;
mixtures{7} = GaAs_mixture2;

% mixing vector: the layer structure is
% 1 (GaAsP)
% 2 (GaAs substrate)
% layers with the same number are fitted simultaneously
mixing = [1,2,3,4,5,6,7];

% The layers adopt the crystal structure of substrate
% so they have the same in-plane lattice constant.
%
% layer materials are GaAsP, GaAs
%
% could be also [GaAs_xyspace, GaAs_xyspace]
rel = [0, 0, 0, 0, 0, 0, 1];
rel_min = [0, 0, 0, 0, 0, 0, 1];
rel_max = [0, 0, 0, 0, 0, 0, 1];

% no instrument convolution (in radians)
stddevrad = 0;

% layer thickness
d_min = [10,5,10,5,10,5,0]*1e-9;
d = [22,12,18,8,20,10,0]*1e-9;
d_max = [30,15,30,15,30,15,0]*1e-9;

%d_min = [54e-9,0.0];
%d = [54e-9,0.0];
%d_max = [54e-9,0.0];

% composition
p_min = [0, 0.05, 0, 0.05, 0, 0.05, 0];
p = [0, 0.12, 0, 0.08, 0, 0.10, 0];
p_max = [0, 0.15, 0, 0.15, 0, 0.15, 0];

%p_min = [0.36,0];
%p = [0.36,0];
%p_max = [0.36,0];

% normalization: full intensity in decibels
prodfactor_min = 55;
prodfactor = 70;
prodfactor_max = 85;

% systematic error in measurement angle (in radians)
thetaoffset_min = -0.05*pi/180;
thetaoffset = 0.03*pi/180;
thetaoffset_max = 0.05*pi/180;

% sum term in decibels
% don't fit since background intensity is below photon counting noise
% in this measurement
sumterm_min = -30;
sumterm = 0;
sumterm_max = 5;

% should be 3..10 times the number of effective fitting parameters
% (in this case, 15 .. 50)
npop = 150;
niter = 500;

% initialize fitting
ctx = fitDE_initXRD(theta, ones(size(theta)), mixtures, lambda, stddevrad, rel_min, rel, rel_max, d_min, d, d_max, p_min, p, p_max, prodfactor_min, prodfactor, prodfactor_max, sumterm_min, sumterm, sumterm_max, thetaoffset_min, thetaoffset, thetaoffset_max, mixing, 'CovDE', npop);

%d = (linspace(25,75,101)*1e-9)';
%d = 50e-9;

om = ones(size(d));

a = time;
for n = 1:100
  R = XRDindividuals(makeXRDindividuals(prodfactor,sumterm,thetaoffset,d,p,rel), ctx.q);
end
b = time;
(b-a)/100*1e3
plot(theta, log(R));
pause();
results = [theta'*180/pi,R'];
save -ascii ingaas_sl.txt results
