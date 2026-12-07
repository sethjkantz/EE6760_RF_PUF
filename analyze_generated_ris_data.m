%% Slides 8 and 9: simulated ON-state RIS fingerprints
% Run this script from MATLAB. Place the corrected CSV beside this file.
% All analysis and plotting use MATLAB. For an exact replay of the earlier
% Monte Carlo counts, use the NumPy random stream via MATLAB's Python bridge.
% With base MATLAB alone the same experiment runs with a different noise draw.
root = fileparts(mfilename('fullpath'));

runDir = fullfile('/home/seth/Documents/Classes/EE6760/Project/EE6560_RF_PUF', ...
    'ris_runs', '100cells_simscape_20261206_160042_075');
csvFile = fullfile(runDir, 'ris_master_results.csv');
assert(isfile(csvFile), 'Cannot find sweep results: %s', csvFile);

targetID = 16;
seed = 42;
tryNumPy = true;         % false forces MATLAB's native random stream
%outDir = fullfile(root,'ris_slide_outputs');
outDir = fullfile(runDir, 'ris_slide_outputs');

if ~isfolder(outDir)
    mkdir(outDir);
end

%% One row per cell, one column per matched (frequency, current, temperature)
R = readtable(csvFile);
disp(csvFile);
disp(unique(R.Cell));
fprintf('Number of cells: %d\n', numel(unique(R.Cell)));R = R(strcmpi(string(R.State),"ON"),:);
keys = {'Frequency_Hz','IF_mA','Temperature_C'};
challenges = sortrows(unique(R(:,keys)),keys);
ids = unique(R.Cell);
nCells = numel(ids);
nPoints = height(challenges);
assert(nCells >= 2 && nPoints > 0,'At least two cells with ON data are required.');
G = complex(zeros(nCells,nPoints));
Gtheory = G;
for k = 1:nCells
    rows = sortrows(R(R.Cell==ids(k),:),keys);
    assert(isequal(rows(:,keys),challenges),'Missing or duplicate challenges for Cell %g.',ids(k));
    G(k,:) = complex(rows.Gamma_real,rows.Gamma_imag).';
    Gtheory(k,:) = complex(rows.Gamma_theory_real,rows.Gamma_theory_imag).';
end
assert(all(isfinite(G(:))) && all(isfinite(Gtheory(:))),'Nonfinite reflection data.');
target = find(ids==targetID);
assert(isscalar(target),'Target cell is missing.');
other = find(ids~=targetID);
fprintf('Source: %s\n%d cells, %d ON challenges per cell.\n',csvFile,nCells,nPoints);

%% Slide 8: distances between complete complex fingerprints
pairs = nchoosek(1:nCells,2);
baseline = challenges.Frequency_Hz==4.3e9 & challenges.IF_mA==10 & challenges.Temperature_C==25;
assert(nnz(baseline)==1,'Missing the original 4.3 GHz, 10 mA, 25 deg C challenge.');
pairRMS = @(A) sqrt(mean(abs(A(pairs(:,1),:)-A(pairs(:,2),:)).^2,2));
dist = pairRMS(G);
distTheory = pairRMS(Gtheory);
distBase = pairRMS(G(:,baseline));
pairTable = table(ids(pairs(:,1)),ids(pairs(:,2)),dist,distTheory,distBase, ...
    'VariableNames',{'CellA','CellB','SimscapeRMS','TheoryRMS','BaselineRMS'});
pairTable = sortrows(pairTable,'SimscapeRMS');
[minTheory,kTheory] = min(distTheory);
fprintf('Closest simulated pair: %g and %g; RMS %.9g\n',pairTable.CellA(1),pairTable.CellB(1),min(dist));
fprintf('Closest analytical pair: %g and %g; RMS %.9g\n',ids(pairs(kTheory,1)),ids(pairs(kTheory,2)),minTheory);
fprintf('Median simulated RMS %.9g; baseline minimum %.9g; ratio %.3fx\n', ...
    median(dist),min(distBase),min(dist)/min(distBase));
targetDistances = sqrt(mean(abs(G(other,:)-G(target,:)).^2,2));
[rankedDistance,order] = sort(targetDistances);
nearest = other(order(1));
fig8 = figure('Name','Slide 8 - Target fingerprint');
set(fig8, 'WindowStyle', 'normal', 'Units', 'pixels', ...
    'Position', [50 80 1500 650], 'Color', 'w');
b = bar(rankedDistance,'FaceColor','flat');
b.CData = repmat([0.23 0.45 0.59],numel(other),1);
b.CData(1,:) = [0.83 0.37 0.14];
tickIdx = unique([1, 5:5:numel(other), numel(other)]);
xticks(tickIdx);
xticklabels(string(ids(other(order(tickIdx)))));
set(gca, 'FontSize', 13);
title(sprintf('Distance from Cell %g across %d ON challenges',targetID,nPoints));
grid on;
writetable(pairTable,fullfile(outDir,'slide8_pair_distances.csv'));
exportgraphics(fig8,fullfile(outDir,'slide8_target_distances.png'),'Resolution',300);

%% Slide 8 companion: RMS shortest angular difference, degrees
% Match operating points first, wrap each phase difference, then take RMS.
assert(all(abs(G(:))>0),'Phase is undefined for a zero reflection coefficient.');
phaseDeltaDeg = rad2deg(angle(G(other,:).*conj(G(target,:))));
phaseRMS = sqrt(mean(phaseDeltaDeg.^2,2));
[phaseSorted,phaseOrder] = sort(phaseRMS);
phaseTable = table(ids(other(phaseOrder)),phaseSorted, ...
    'VariableNames',{'ComparisonCell','RMS_phase_distance_deg'});
disp(phaseTable);
writetable(phaseTable,fullfile(outDir,'slide8_phase_distances.csv'));
figPhase = figure('Name','Slide 8 - Phase distance');
bars = bar(phaseSorted,'FaceColor','flat');
bars.CData = repmat([0.23 0.45 0.59],numel(other),1);
bars.CData(1,:) = [0.83 0.37 0.14];
xticks(1:numel(other)); xticklabels(string(phaseTable.ComparisonCell));
xlabel('Comparison cell'); ylabel('RMS phase difference (degrees)');
title(sprintf('Phase distance from Cell %g across %d ON challenges',targetID,nPoints));
grid on;
exportgraphics(figPhase,fullfile(outDir,'slide8_phase_distances.png'),'Resolution',300);

%% Slide 9: independent enrollment, calibration and test reads
% Each read has nPoints complex observations. Sigma is the SD of EACH I/Q
% component. The verifier sees only complex responses. Device IDs score outcomes.
sigmaList = [0.00025; 0.00050; 0.00100];
nEnroll = 30; nCal = 500; nTest = 1000;
useNumPy = false;
if tryNumPy
    try
        probe = py.numpy.random.default_rng(int64(seed));
        probeArray = double(probe.standard_normal(py.tuple({int64(2),int64(3)})));
        useNumPy = isequal(size(probeArray),[2 3]);
    catch
        useNumPy = false;
    end
end
if useNumPy
    backend = "NumPy default_rng";
else
    backend = "MATLAB mt19937ar";
end
fprintf('Monte Carlo generator: %s (seed %d)\n',backend,seed);
nLevels = numel(sigmaList);
tau = zeros(nLevels,1);
targetAccepted = zeros(nLevels,1);
acceptCounts = zeros(nLevels,nCells);
for k = 1:nLevels
    % Reset so all three noise levels see the same standardized draws.
    if useNumPy
        stream = py.numpy.random.default_rng(int64(seed));
    else
        stream = RandStream('mt19937ar','Seed',seed);
    end
    noise = @(n) sigmaList(k)*complexNoise(stream,useNumPy,n,nPoints);
    template = mean(G(target,:) + noise(nEnroll),1);
    score = @(reads) sqrt(mean(abs(reads-template).^2,2));
    cal = sort(score(G(target,:) + noise(nCal)));
    % Linear-interpolated empirical 95th percentile (NumPy default convention).
    pos = 1 + 0.95*(nCal-1);
    tau(k) = cal(floor(pos)) + (pos-floor(pos))*(cal(ceil(pos))-cal(floor(pos)));
    genuine = score(G(target,:) + noise(nTest));
    targetAccepted(k) = nnz(genuine<=tau(k));
    acceptCounts(k,target) = targetAccepted(k);
    for j = other(:).'
        impostor = score(G(j,:) + noise(nTest));
        acceptCounts(k,j) = nnz(impostor<=tau(k));
    end
end
falseAccepts = sum(acceptCounts(:,other),2);
nOtherTrials = nTest*numel(other);
slide9 = table(sigmaList,tau,targetAccepted,repmat(nTest,nLevels,1), ...
    falseAccepts,repmat(nOtherTrials,nLevels,1),acceptCounts(:,nearest), ...
    100*falseAccepts/nOtherTrials,100*(1-targetAccepted/nTest), ...
    'VariableNames',{'SigmaIQ','Threshold','GenuineAccepts','GenuineTrials', ...
    'FalseAccepts','ImpostorTrials','NearestCellFalseAccepts','FAR_pct','FRR_pct'});
fprintf('Nearest alternative to Cell %g is Cell %g (%d trials per noise level).\n', ...
    targetID,ids(nearest),nTest);
disp(slide9);
writetable(slide9,fullfile(outDir,'slide9_verification.csv'));
fig9 = figure('Name','Slide 9 - Noisy verification');
bar([100*targetAccepted/nTest,100*falseAccepts/nOtherTrials,100*acceptCounts(:,nearest)/nTest]);
xticks(1:nLevels); xticklabels(compose('%.5f',sigmaList));
xlabel('Assumed noise SD per I/Q component'); ylabel('Accepted trials (%)');
title(sprintf('Noisy verification of Cell %g',targetID)); grid on;
legend('Genuine reads','All other cells',sprintf('Cell %g only',ids(nearest)), ...
    'Location','best');
exportgraphics(fig9,fullfile(outDir,'slide9_verification.png'),'Resolution',300);
fprintf('Outputs: %s\n',outDir);

function z = complexNoise(stream,useNumPy,nReads,nPoints)
    if useNumPy
        shape = py.tuple({int64(nReads),int64(nPoints)});
        re = double(stream.standard_normal(shape));
        im = double(stream.standard_normal(shape));
    else
        re = randn(stream,nReads,nPoints);
        im = randn(stream,nReads,nPoints);
    end
    z = complex(re,im);
end
