clear; clc;
rng(1);                    % Reproducible random draws

N = 200000;                % Number of samples

% Excelitas C30662L-200, datasheet operating conditions
pdDiameter = 200e-6;         % Active diameter, meters
apdGain = 10;               % Separate from M = number of lenses
responsivity = 9.4;         % A/W, already includes apdGain
darkNoiseDensity = 0.80e-12; % A/sqrt(Hz)

% Receiver array: two lenses, coordinates in meters
% Seven lenses: one center + six around a hexagon
spacing = 0.2;                 % Nearest-neighbor spacing, meters
angles = (0:5) * pi/3;          % 0, 60, 120, ..., 300 degrees

lensX = [0, spacing*cos(angles)];
lensY = [0, spacing*sin(angles)];

M = numel(lensX);               % M = 7
% Pointing displacement: means and standard deviations in meters
muXp = 0;
muYp = 0;
sigmaXp = 0.1;
sigmaYp = 0.1;

altitude = 500e3;            % 700 km
beamHalfAngle = 20e-6;       % 20 microradians, 1/e^2 half-angle
wd = altitude * beamHalfAngle; % Approx. 10 m beam radius

lensDiameter = 0.07;        % Keep 10 cm lenses
ra = lensDiameter / 2;

v = sqrt(pi)*ra / (sqrt(2)*wd);
A0 = erf(v)^2;
wEq = sqrt(wd^2 * sqrt(pi)*erf(v) ...
     / (2*v*exp(-v^2)));

% Turbulence
sigmaR2 = 0.1;             % Rytov variance, weak regime
% Pairwise distances between lens centers
distance = sqrt((lensX(:) - lensX(:).').^2 ...
              + (lensY(:) - lensY(:).').^2);

% Illustrative turbulence correlation model
correlationLength = 0.3;        % Meters; placeholder parameter
rho = exp(-distance / correlationLength);

% Optical signal level used by the simplified model
Pt = 0.2;                  % Watts
etaOpt = 0.5;              % Fixed optical transmission efficiency

% Excelitas C30662L-200 at avalanche gain 10
responsivity = 9.4;         % A/W, includes avalanche gain
darkNoiseDensity = 0.80e-12;% A/sqrt(Hz)

% Assumed receiver electronics
noiseBandwidth = 10e6;      % Equivalent noise bandwidth, Hz
electronicsNoiseDensity = 2e-12; % A/sqrt(Hz)

% Per-detector constant noise variance, A^2
noiseVariance = ...
    (darkNoiseDensity^2 + electronicsNoiseDensity^2) ...
    * noiseBandwidth;

% Reference electrical SNR, before modeled channel losses
gammaBar = (responsivity * etaOpt * Pt)^2 / noiseVariance;
gammaBar_dB = 10*log10(gammaBar);

% Required instantaneous SNR
gammaTh_dB = 10;
gammaTh = 10^(gammaTh_dB/10);

b = sqrt(M * gammaTh / gammaBar);
% These distribution parameters represent ONE location/month.
% Replace them with the fitted parameters for your selected cell.

% Ground receiver: Cleveland, Ohio
latitude  = 41.5;
longitude = -81.7;
month = 3;                     % March

% Rough estimates from the published March maps.
% These are ordinary attenuation statistics in dB.
meanLiquid = 6;
stdLiquid  = 8;

meanIce = 28;
stdIce  = 33;

meanAerosol = 0.14;
stdAerosol  = 0.11;

% Liquid clouds: gamma parameters
kL = (meanLiquid / stdLiquid)^2;
thetaL = stdLiquid^2 / meanLiquid;

% Ice clouds: gamma parameters
kI = (meanIce / stdIce)^2;
thetaI = stdIce^2 / meanIce;

% Aerosols: lognormal parameters
sigmaAer = sqrt(log(1 + (stdAerosol / meanAerosol)^2));
muAer = log(meanAerosol) - sigmaAer^2 / 2;

% Generate independent atmospheric attenuation samples
AL   = thetaL * randg(kL, N, 1);
AI   = thetaI * randg(kI, N, 1);
AAer = exp(muAer + sigmaAer * randn(N, 1));

% Total atmospheric attenuation, dB
A = AL + AI + AAer;

xp = muXp + sigmaXp * randn(N, 1);
yp = muYp + sigmaYp * randn(N, 1);

% Each row is one pointing position; each column is one lens.
% Work with logarithms for numerical stability.
logP = log(A0) ...
     - 2 * ((xp - lensX).^2 + (yp - lensY).^2) / wEq^2;
% Turbulence covariance: SIMO Eq. (13)
C = expm1(sigmaR2) * rho;

% Stable calculation of log(sum(p_i))
rowMax = max(logP, [], 2);
scaledP = exp(logP - rowMax);
scaledSum = sum(scaledP, 2);

logMeanH = rowMax + log(scaledSum);

% weights_i = p_i / sum(p_i)
weights = scaledP ./ scaledSum;

% Relative variance v_H / m_H^2
relativeVariance = sum((weights * C) .* weights, 2);

sigmaH2 = log1p(relativeVariance);
sigmaH = sqrt(sigmaH2);
muH = logMeanH - sigmaH2 / 2;
qArgument = (muH - log(b) - (log(10)/10)*A) ./ sigmaH;

conditionalOutage = 0.5 * erfc(qArgument / sqrt(2));

Pout = mean(conditionalOutage);

% Estimated numerical sampling uncertainty
standardError = std(conditionalOutage) / sqrt(N);

fprintf('Outage probability: %.6f\n', Pout);
fprintf('Outage percentage:  %.3f %%\n', 100*Pout);