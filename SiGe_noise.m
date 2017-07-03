lambda = 1.54056e-10;

matZ = matdb;

Si = Zmat2mat(matZ.Si_004, lambda);
Ge = Zmat2mat(matZ.Ge_004, lambda);

Si_mixture = {1.0, Si};
Ge_mixture = {1.0, Ge};

Si_mixture2.first = Si_mixture;
Si_mixture2.second = Si_mixture;
Si_mixture2.x = 0;

SiGe_mixture2.first = Si_mixture;
SiGe_mixture2.second = Ge_mixture;
SiGe_mixture2.x = 0.092;
%SiGe_mixture2.x = 0.15;

mixtures{1} = SiGe_mixture2;
mixtures{2} = Si_mixture2;

% not strained
[Si_suscdata,Si_xyspace,Si_zspace] = matsusc(Si_mixture2, 0);

% strained
[SiGe_suscdata,SiGe_xyspace,SiGe_zspace] = matsusc(SiGe_mixture2, Si_xyspace);


%zspace = [5.67, 5.6532];
d = [65; 0]*1e-9;
zspace = [SiGe_zspace; Si_zspace];
suscdata = [SiGe_suscdata; Si_suscdata];

theta_B = asin(lambda./(2*zspace)); % Bragg's law. Order of reflection already included in zspace
theta_Bs = theta_B(end);
theta = linspace(theta_Bs-3600*pi/180/3600, theta_Bs+1800*pi/180/3600, 500);

meas = XRDCurve(lambda, d, zspace, suscdata, theta, 0, 0);
meas = poissrnd(meas*1e6)/1e6;

title('(400) reflection of 65 nm strained layer of SiGe on a Si substrate');


d_min = [60, 0]*1e-9;
d = [65, 0]*1e-9;
d_max = [70, 0]*1e-9;

prodfactor_min = -10;
prodfactor = 0;
prodfactor_max = 10;

sumterm_min = -100;
sumterm = -100;
sumterm_max = -100;

rel_min = [0,1];
rel = [0,1];
rel_max = [0,1];

x_min = [0.05, 0];
x = [0.09, 0];
x_max = [0.15, 0];

x = x_min;
d = d_min;

thetaoffset_min = -0.05*pi/180;
thetaoffset = 0;
thetaoffset_max = 0.05*pi/180;

indices = [1,2];

ctx = fitDE_initXRD(theta, meas, mixtures, lambda, 0, rel_min, rel, rel_max, d_min, d, d_max, x_min, x, x_max, prodfactor_min, prodfactor, prodfactor_max, sumterm_min, sumterm, sumterm_max, thetaoffset_min, thetaoffset, thetaoffset_max, indices, 'DE', 40);

for n = 1:100
  ctx = fitDE(ctx);
end

d = fitDE_extract_d(best)
x = fitDE_extract_x(best)
rel = fitDE_extract_rel(best)

R = XRDindividuals(fitDE_best(ctx), ctx.q);

plot(180*3600*(theta-theta_Bs)/pi, 10*log(meas)/log(10),
     180*3600*(theta-theta_Bs)/pi, 10*log(R)/log(10));

xlabel('Deviation from Bragg''s angle (seconds)');
ylabel('Reflectivity (dB)');
legend('65 nm SiGe on Si, measurement', 'simulation');
pause;
