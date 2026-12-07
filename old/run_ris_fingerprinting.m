function out = run_ris_fingerprinting(cellParams, targetRow)
%RUN_RIS_FINGERPRINTING Verify an enrolled simulated ON-state RIS unit cell.
%   out = run_ris_fingerprinting();  % reproducible population of 100 cells
%   out = run_ris_fingerprinting(readtable('ris_master_cell_parameters.csv'), 1);
%   Put this file beside run_ris_master.m. The updated two-input
%   diode_on_resistance.m and substrate_impedance.m must be on the MATLAB
%   path, beside this file, or in its src subfolder. No Simscape run needed.
%   out.summary contains held-out decision counts and rates (fractions).
%   out.testScores rows are independent reads conditional on the device.
%   Repeated reads of one impostor do not represent independent devices.

root = fileparts(mfilename('fullpath'));
if isfolder(fullfile(root,'src'))
    addpath(fullfile(root,'src'));
end
if nargin < 2
    targetRow = 1;
end
previousRng = rng;
restoreRng = onCleanup(@() rng(previousRng)); %#ok<NASGU>
rng(42,'twister');
if nargin < 1 || isempty(cellParams)
    % Same nominal values, independent uniform tolerances and column draw
    % order as run_ris_master. Each device retains its row across all trials.
    n = 100;
    scale = @(tol) 1 + tol*(2*rand(n,1)-1);
    cellParams = table((1:n)',0.10e-12*scale(.05),0.22e-12*scale(.05), ...
        0.70e-9*scale(.05),2.65*scale(.02),3e-3*scale(.01),scale(.05), ...
        'VariableNames',{'Cell','Cgap_F','Coff_F','Lpin_H','EpsRef','Thickness_m','RonScale'});
end
required = {'Cell','Cgap_F','Lpin_H','EpsRef','Thickness_m','RonScale'};
assert(istable(cellParams) && all(ismember(required,cellParams.Properties.VariableNames)), ...
    'Supply the cell-parameter table produced by run_ris_master.');
nCells = height(cellParams);
assert(nCells >= 2 && numel(unique(cellParams.Cell)) == nCells,'Need at least two distinct cell IDs.');
validateattributes(targetRow,{'numeric'},{'scalar','integer','>=',1,'<=',nCells});

% All jitter and noise values below are illustrative measurement assumptions.
cfg.frequencyHz = 4.3e9;
cfg.alphaEps = -100e-6;
cfg.temperatureToleranceC = 0.5;    % independent uniform +/- per read
cfg.iqSigma = 0.001;                % additive Gaussian SD per real/imag part of Gamma
cfg.nEnroll = 30;
cfg.nCal = 200;
cfg.nTest = 200;                   % per device
cfg.targetAcceptFraction = 0.95;    % threshold set using target calibration only
cfg.measurementSeed = 73;
% Columns are four sequential reads. Both protocols use the same bias
% sequence and number of reads. Only the last two temperature settings vary.
cfg.protocol = ["Room only"; "Room + heated"];
cfg.temperatureC = [25 25 25 25; 25 25 65 65];
cfg.currentmA = [1 10 1 10];
% The diode helper uses 500 MHz data at 4.3 GHz. This model assumes a
% calibrated reference plane, settled temperature and no wireless channel.
rng(cfg.measurementSeed,'twister');
nProtocols = numel(cfg.protocol);
nPoints = numel(cfg.currentmA);
testScores = zeros(cfg.nTest,nCells,nProtocols);
templates = complex(zeros(nProtocols,nPoints));
threshold = zeros(nProtocols,1);
calScores = zeros(cfg.nCal,nProtocols);
target = cellParams(targetRow,:);

% Pair the two protocols using the same errors. Use independent draws for
% enrollment, calibration and each held-out cell's test measurements.
enroll = measureProtocols(target,cfg.nEnroll,cfg);
cal = measureProtocols(target,cfg.nCal,cfg);
for p = 1:nProtocols
    templates(p,:) = mean(enroll(:,:,p),1);
    calScores(:,p) = distanceToTemplate(cal(:,:,p),templates(p,:));
    sorted = sort(calScores(:,p));
    threshold(p) = sorted(ceil(cfg.targetAcceptFraction * cfg.nCal));
end
for d = 1:nCells
    test = measureProtocols(cellParams(d,:),cfg.nTest,cfg);
    for p = 1:nProtocols
        testScores(:,d,p) = distanceToTemplate(test(:,:,p),templates(p,:));
    end
end

other = find((1:nCells) ~= targetRow);
falseAccept = zeros(nProtocols,1);
falseReject = zeros(nProtocols,1);
perCellAccept = zeros(nCells,nProtocols);
figure('Name','Held-out RIS unit-cell verification');
for p = 1:nProtocols
    genuine = testScores(:,targetRow,p);
    impostor = reshape(testScores(:,other,p),[],1);
    falseAccept(p) = nnz(impostor <= threshold(p));
    falseReject(p) = nnz(genuine > threshold(p));
    perCellAccept(:,p) = mean(testScores(:,:,p) <= threshold(p),1).';
    subplot(1,nProtocols,p);
    % Empirical cumulative probability: at the threshold the two curves
    % give genuine acceptance and false acceptance, respectively.
    stairs(sort(genuine),(1:numel(genuine))/numel(genuine),'LineWidth',1.5);
    hold on;
    stairs(sort(impostor),(1:numel(impostor))/numel(impostor),'LineWidth',1.5);
    xline(threshold(p),'--');
    xlabel('RMS complex reflection distance'); ylabel('Fraction at or below distance');
    title(cfg.protocol(p)); grid on;
    legend('Target','Other cells','Threshold','Location','best');
end
nGenuine = repmat(cfg.nTest,nProtocols,1);
nImpostor = repmat(cfg.nTest*numel(other),nProtocols,1);
out.summary = table(cfg.protocol,threshold,falseReject,nGenuine,falseReject./nGenuine, ...
    falseAccept,nImpostor,falseAccept./nImpostor,'VariableNames', ...
    {'Protocol','Threshold','FalseRejects','TargetTrials','FRR','FalseAccepts','OtherTrials','FAR'});
out.perCell = table(cellParams.Cell,perCellAccept(:,1),perCellAccept(:,2), ...
    'VariableNames',{'Cell','RoomAcceptFraction','HeatedProtocolAcceptFraction'});
out.targetID = target.Cell;
out.parameters = cellParams;
out.settings = cfg;
out.templates = templates;
out.calibrationScores = calScores;
out.testScores = testScores;
disp(out.summary);
end

function responses = measureProtocols(cellRow,nReads,cfg)
% One row is a complete verification attempt. Use the same error draws
% for matched protocols but independent draws across the four read slots.
nPoints = numel(cfg.currentmA);
tError = cfg.temperatureToleranceC*(2*rand(nReads,nPoints)-1);
noise = cfg.iqSigma*(randn(nReads,nPoints) + 1j*randn(nReads,nPoints));
responses = complex(zeros(nReads,nPoints,numel(cfg.protocol)));
w = 2*pi*cfg.frequencyHz;
eta0 = 376.730313668;
for p = 1:numel(cfg.protocol)
    for k = 1:nPoints
        t = cfg.temperatureC(p,k) + tError(:,k);
        zSub = substrate_impedance(t,cfg.alphaEps,cellRow.EpsRef,cfg.frequencyHz,cellRow.Thickness_m);
        rOn = cellRow.RonScale * diode_on_resistance(t,cfg.currentmA(k));
        zPin = rOn + 1j*w*cellRow.Lpin_H;
        zIn = 1 ./ (1./zSub + 1j*w*cellRow.Cgap_F + 1./zPin);
        gamma = (zIn-eta0)./(zIn+eta0);
        assert(all(isfinite(gamma) & abs(gamma) <= 1+1e-10),'Invalid noiseless passive reflection.');
        responses(:,k,p) = gamma + noise(:,k);
    end
end
end

function score = distanceToTemplate(readings,reference)
score = sqrt(mean(abs(readings-reference).^2,2));
end
