%% run_ris_master_if_freq_sweep.m
% Random variations experiment: Ncells RIS cells with fixed manufacturing offsets.
% Test each at -55, -15, 25, 65 and 100 deg C in OFF and in ON at
% 0.2, 10 and 100 mA. Compare all cell pairs using complex reflection.
% Both states share Cgap and Lpin (+/-5%), permittivity (+/-2%) and
% thickness (+/-1%). Coff (+/-5%) affects OFF; RonScale (+/-5%) affects ON.
%
% REQUIRES (same folder or MATLAB path):
%   substrate_impedance.m (in src)
%   diode_on_resistance.m (in src)
%   RIS_Off_State.slx (in same loc)
%   RIS_On_State.slx (in same loc)
%
% EXPECTED BLOCK PARAMETERS (numeric variables, with SI units):
% RIS_Off_State: Cgap_cell [F], Coff_cell [F], Loff_cell [H],
%                Zc_sub [Ohm], tau_sub [s]
%   To Workspace names: V_RIS_off, I_RIS_off (Timeseries)
% RIS_On_State:  Cgap_cell [F], Ron_cell [Ohm], Lon_cell [H],
%                Zc_sub [Ohm], tau_sub [s]
%   To Workspace names: V_RIS_on, I_RIS_on (Timeseries)
%
% The RF sources must reference f0 or wave_freq in Hz (or 2*pi*f0 in rad/s).
% Both Simscape models MUST use the SAME sinusoidal source frequency f0,
% with the current sensor AFTER source series resistance and measuring
% current INTO the three parallel RIS branches. The voltage sensor must
% span these RIS branches only (not the source's series resistance).
%
% Physical modeling limitations:
%   - Cells are independent, uncoupled one-port equivalent circuits.
%   - The 376.73 Ohm reference is for an effective free-space surface
%     impedance at normal incidence, not a generic circuit port.
%   - Reflected E-field assumes E_inc_peak = 1 V/m at that reference plane.
%   - PIN resistance data: current-dependent, measured at 500 MHz. Applying them
%     at the four probe frequencies is an unvalidated frequency extrapolation.
%   - Tolerances and dielectric temperature coefficient are assumptions,
%     not verified manufacturing or material data.

clearvars;
clc;
rng(42, 'twister');   % Reproducible, fixed manufacturing differences

srcDir = fullfile(fileparts(mfilename('fullpath')), 'src');
if isfolder(srcDir)
    addpath(srcDir);
end

%% 1) USER SETTINGS
Ncells = 100;                       % Debug with 2 first
Tlist = [-55 -15 25 65 100];     % Debug with [25 65] first (deg C)
IFlist_mA = [0.2 10 100];         % Forward bias for ON only
conditionCurrent = [NaN IFlist_mA];
conditionLabels = ["OFF", "ON " + string(IFlist_mA) + " mA"];
nConditions = numel(conditionCurrent);
frequency_Hz = [915e6 2.4e9 4.3e9 6e9];
nF = numel(frequency_Hz);
alpha_eps = -100e-6;              % 1/deg C; illustrative value
runSimscape = true;               % false = very fast analytical-only test
simulationCycles = 86;            % Same settling and fitting budget at every frequency
maxStep_s = 2e-12;                % 2 ps; adjust based on convergence
fitCycles = 20;                   % Last 20 periods for phasor extraction
E_inc_peak = 1;                   % V/m, normalized incident E amplitude
eta0 = 376.730313668;            % Ohm, free-space plane-wave impedance

modelNames = {'RIS_Off_State','RIS_On_State'};
vNames = {'V_RIS_off','V_RIS_on'};
iNames = {'I_RIS_off','I_RIS_on'};
stateNames = {'OFF','ON'};

%% 2) NOMINAL COMPONENTS / BOUNDED ILLUSTRATIVE TOLERANCES
Cgap0 = 0.10e-12;                 % F; common to ON and OFF
Coff0 = 0.22e-12;                 % F; OFF only
Lpin0 = 0.70e-9;                  % H; same physical package in ON/OFF
eps_r_ref0 = 2.65;                % Relative permittivity at 25 C
h0 = 3e-3;                       % m; common substrate thickness

% Uniform offsets in [-tolerance,+tolerance], sampled once PER CELL.
variation = @(tol) (1 + tol*(2*rand(Ncells,1)-1));
cellParams = table( ...
    (1:Ncells)', ...
    Cgap0*variation(0.05), ...
    Coff0*variation(0.05), ...
    Lpin0*variation(0.05), ...
    eps_r_ref0*variation(0.02), ...
    h0*variation(0.01), ...
    variation(0.05), ...
    'VariableNames', {'Cell','Cgap_F','Coff_F','Lpin_H', ...
                      'EpsRef','Thickness_m','RonScale'});

% Because the two circuit states are evaluated on the SAME row of
% cellParams, they share the exact same Cgap, Lpin, epsRef and thickness.
modeName = 'analytical';
if runSimscape
    modeName = 'simscape';
end
runName = sprintf('%dcells_%s_%s',Ncells,modeName,datestr(now,'yyyymmdd_HHMMSS_FFF'));
runDir = fullfile(fileparts(mfilename('fullpath')),'ris_runs',runName);
[ok,msg,msgID] = mkdir(runDir);
assert(ok && isempty(msgID),'Could not create a fresh output folder %s: %s',runDir,msg);
fprintf('Run folder: %s\n',runDir);
paramsFile = fullfile(runDir,'ris_master_cell_parameters.csv');
writetable(cellParams,paramsFile);
savedParams = readtable(paramsFile);
assert(isequal(savedParams.Cell,(1:Ncells)'), 'Parameter CSV cell IDs are incomplete.');

%% 3) PREPARE MODELS AND RESULTS
if runSimscape
    for s = 1:2
        assert(bdIsLoaded(modelNames{s}) || ~isempty(which([modelNames{s} '.slx'])), ...
            'Could not find model %s.slx on MATLAB path.',modelNames{s});
        load_system(modelNames{s});
    end
end

nT = numel(Tlist);
ZinTheory = complex(nan(Ncells,nT,nConditions,nF));
GammaTheory = complex(nan(Ncells,nT,nConditions,nF));
ZinMeasured = complex(nan(Ncells,nT,nConditions,nF));
GammaMeasured = complex(nan(Ncells,nT,nConditions,nF));
RonUsed = nan(Ncells,nT,nConditions);        % OFF left NaN by design
epsUsed = nan(Ncells,nT);

%% 4) SIMULATE EACH PHYSICAL CELL IN BOTH STATES AT ALL TEMPERATURES
for jf = 1:nF
    f0 = frequency_Hz(jf);
    wave_freq = f0;
    stopTime_s = simulationCycles/f0;
    for d = 1:Ncells
        for k = 1:nT
            T_C = Tlist(k);

            % Reuse the SAME substrate and gap for ON and OFF simulations.
            [Zsub,Zc_sub,tau_sub,eps_r_T] = substrate_impedance( ...
                T_C, alpha_eps, cellParams.EpsRef(d), f0, ...
                cellParams.Thickness_m(d));
            Cgap_cell = cellParams.Cgap_F(d);
            Lpin_cell = cellParams.Lpin_H(d);
            Coff_cell = cellParams.Coff_F(d);
            epsUsed(d,k) = eps_r_T;
            w = 2*pi*f0;
            for q = 1:nConditions
                if q == 1
                    s = 1;
                    Zpin = 1j*w*Lpin_cell + 1/(1j*w*Coff_cell);
                else
                    s = 2;
                    Ron_cell = diode_on_resistance(T_C,conditionCurrent(q))*cellParams.RonScale(d);
                    RonUsed(d,k,q) = Ron_cell;
                    Zpin = Ron_cell + 1j*w*Lpin_cell;
                end
                Ytotal = 1/Zsub + 1j*w*Cgap_cell + 1/Zpin;
                ZinTheory(d,k,q,jf) = 1/Ytotal;
                GammaTheory(d,k,q,jf) = (ZinTheory(d,k,q,jf)-eta0) / ...
                                      (ZinTheory(d,k,q,jf)+eta0);

                if runSimscape
                    simIn = Simulink.SimulationInput(modelNames{s});
                    simIn = simIn.setVariable('Cgap_cell',Cgap_cell);
                    simIn = simIn.setVariable('Zc_sub',Zc_sub);
                    simIn = simIn.setVariable('tau_sub',tau_sub);
                    simIn = simIn.setVariable('f0',f0);
                    simIn = simIn.setVariable('wave_freq',wave_freq);

                    if s == 1
                        simIn = simIn.setVariable('Coff_cell',Coff_cell);
                        simIn = simIn.setVariable('Loff_cell',Lpin_cell);
                    else
                        simIn = simIn.setVariable('Ron_cell',Ron_cell);
                        simIn = simIn.setVariable('Lon_cell',Lpin_cell);
                    end

                    simIn = simIn.setModelParameter( ...
                        'StopTime',sprintf('%.15g',stopTime_s), ...
                        'MaxStep',sprintf('%.15g',maxStep_s));
                    simOut = sim(simIn);

                    % These are fields of simOut, NOT 'out.V_RIS_on'.
                    try
                        vTS = simOut.get(vNames{s});
                        iTS = simOut.get(iNames{s});
                    catch
                        disp(simOut);
                        error(['Output names not found in %s. Set To Workspace ' ...
                               'names to %s and %s (no out. prefix).'], ...
                               modelNames{s},vNames{s},iNames{s});
                    end

                    [Vphasor,Iphasor] = fundamental_phasors( ...
                        vTS,iTS,f0,fitCycles);
                    ZinMeasured(d,k,q,jf) = Vphasor/Iphasor;
                    GammaMeasured(d,k,q,jf) = (ZinMeasured(d,k,q,jf)-eta0) / ...
                                            (ZinMeasured(d,k,q,jf)+eta0);
                end

                % Display measured value when available; otherwise theory.
                if runSimscape
                    G = GammaMeasured(d,k,q,jf);
                else
                    G = GammaTheory(d,k,q,jf);
                end
                fprintf('Cell %02d/%02d | f=%g GHz | T=%+4.0f C | %3s | |Gamma|=%.6f | phase=%+8.3f deg\n', ...
                    d,Ncells,f0/1e9,T_C,conditionLabels(q),abs(G),rad2deg(angle(G)));
            end
        end
    end
    % Preserve completed frequency bands if a later simulation fails.
    save(fullfile(runDir,sprintf('through_band_%02d.mat',jf)), ...
        'jf','frequency_Hz','Tlist','IFlist_mA','cellParams','runSimscape', ...
        'ZinTheory','GammaTheory','ZinMeasured','GammaMeasured','RonUsed','epsUsed');
end

%% 5) REFLECTED E-FIELD AMPLITUDE AND PHASE
% For a normally incident plane wave, at the chosen reference plane:
%   Eref_phasor = Gamma * Einc_phasor, Einc_peak = 1 V/m here.
if runSimscape
    Zin = ZinMeasured;
    Gamma = GammaMeasured;
else
    Zin = ZinTheory;
    Gamma = GammaTheory;
end
Eref_phasor = E_inc_peak .* Gamma;
Eref_amplitude_Vpm = abs(Eref_phasor);
Gamma_magnitude = abs(Gamma);
Gamma_phase_wrapped_deg = rad2deg(angle(Gamma));
Gamma_phase_unwrapped_deg = rad2deg(unwrap(angle(Gamma),[],2));

% Signed circular phase shift ON minus OFF, in [-180,180] degrees.
phase_diff_ON_minus_OFF_deg = rad2deg(angle( ...
    Gamma(:,:,2:end,:).*conj(Gamma(:,:,1,:))));

%% 6) NUMERICAL DIAGNOSTICS
if runSimscape
    relativeErrorZ = abs(ZinMeasured-ZinTheory)./max(1,abs(ZinTheory));
    fprintf('\nMaximum relative complex-impedance disagreement: %.2f %%\n', ...
        100*max(relativeErrorZ(:)));
    if any(relativeErrorZ(:)>0.05)
        warning(['Some circuit results differ from the analytical model by >5%%. ' ...
                 'Check source frequency, sensor polarity, solver, and transients.']);
    end
    if any(abs(GammaMeasured(:))>1.005)
        warning(['|Gamma| exceeds 1.005 in a passive model. Check phasor ' ...
                 'extraction and input current sign before using PUF results.']);
    end
else
    relativeErrorZ = nan(Ncells,nT,nConditions,nF);
end

%% 7) EXPORT ONE ROW PER CELL / TEMPERATURE / STATE
results = table();
for jf = 1:nF
    for d = 1:Ncells
        for k = 1:nT
            for q = 1:nConditions
                s = 1 + (q > 1);
                results = [results; table( ...
                    d, frequency_Hz(jf), Tlist(k), string(stateNames{s}), conditionCurrent(q), ...
                    cellParams.Cgap_F(d), cellParams.Lpin_H(d), ...
                    epsUsed(d,k), ...
                    RonUsed(d,k,q), ...
                    real(Zin(d,k,q,jf)),imag(Zin(d,k,q,jf)), ...
                    real(Gamma(d,k,q,jf)),imag(Gamma(d,k,q,jf)), ...
                    Gamma_magnitude(d,k,q,jf),Gamma_phase_wrapped_deg(d,k,q,jf), ...
                    Gamma_phase_unwrapped_deg(d,k,q,jf), ...
                    Eref_amplitude_Vpm(d,k,q,jf), ...
                    real(GammaTheory(d,k,q,jf)),imag(GammaTheory(d,k,q,jf)), ...
                    relativeErrorZ(d,k,q,jf), ...
                    'VariableNames',{'Cell','Frequency_Hz','Temperature_C','State','IF_mA', ...
                     'Cgap_F','Lpin_H','EpsilonR','Ron_Ohm', ...
                     'Zin_real_Ohm','Zin_imag_Ohm', ...
                     'Gamma_real','Gamma_imag','Gamma_mag', ...
                     'Gamma_phase_deg','Gamma_phase_unwrapped_deg', ...
                     'Eref_peak_V_per_m','Gamma_theory_real','Gamma_theory_imag', ...
                     'RelativeZError'})]; %#ok<AGROW>
            end
        end
    end
end

% Publish the CSV only after checking every saved challenge against the grid.
pendingFile = fullfile(runDir,'ris_master_results.pending.csv');
resultsFile = fullfile(runDir,'ris_master_results.csv');
writetable(results,pendingFile);
saved = readtable(pendingFile);
[qGrid,tGrid,dGrid,fGrid] = ndgrid(1:nConditions,1:nT,1:Ncells,1:nF);
wantedCurrent = reshape(conditionCurrent(qGrid(:)),[],1);
wantedState = repmat("ON",numel(qGrid),1);
wantedState(qGrid(:)==1) = "OFF";
assert(isequal(saved.Cell,dGrid(:)) && ...
    isequal(saved.Frequency_Hz,reshape(frequency_Hz(fGrid(:)),[],1)) && ...
    isequal(saved.Temperature_C,reshape(Tlist(tGrid(:)),[],1)) && ...
    isequaln(saved.IF_mA,wantedCurrent) && isequal(string(saved.State),wantedState), ...
    'Saved CSV does not match the expected cell and challenge grid: %s',pendingFile);
movefile(pendingFile,resultsFile);
fprintf('Verified %d cells and %d rows in %s\n',Ncells,height(saved),resultsFile);

% Each fingerprint contains one complex Gamma per temperature, condition and frequency.
% RMS distance combines amplitude and circular phase information.
assert(all(isfinite(Gamma(:))), 'Nonfinite reflection coefficient in fingerprint.');
fingerprints = reshape(Gamma,Ncells,[]);
pairs = nchoosek(1:Ncells,2);
delta = fingerprints(pairs(:,1),:) - fingerprints(pairs(:,2),:);
pairDistances = table(pairs(:,1),pairs(:,2),sqrt(mean(abs(delta).^2,2)), ...
    'VariableNames',{'CellA','CellB','RMS_Gamma_Distance'});
for jf = 1:nF
    bandResponse = reshape(Gamma(:,:,:,jf),Ncells,[]);
    bandDelta = bandResponse(pairs(:,1),:) - bandResponse(pairs(:,2),:);
    columnName = matlab.lang.makeValidName(sprintf('RMS_%g_MHz',frequency_Hz(jf)/1e6));
    pairDistances.(columnName) = sqrt(mean(abs(bandDelta).^2,2));
end
pairDistances = sortrows(pairDistances,'RMS_Gamma_Distance');
disp('Closest pair across the full sweep:');
disp(pairDistances(1,:));
fprintf('A repeat-read RMS error below %.6g guarantees nearest-template separation for exact templates.\n', ...
    pairDistances.RMS_Gamma_Distance(1)/2);
writetable(pairDistances,fullfile(runDir,'ris_master_pair_distances.csv'));
save(fullfile(runDir,'ris_master_results.mat'), 'runSimscape', 'cellParams','results','Tlist','IFlist_mA','conditionLabels','pairDistances', ...
    'frequency_Hz','alpha_eps','eta0','E_inc_peak','Zin','Gamma', ...
    'ZinTheory','GammaTheory','ZinMeasured','GammaMeasured', ...
    'RonUsed','epsUsed','Eref_phasor','Eref_amplitude_Vpm', ...
    'Gamma_phase_wrapped_deg','Gamma_phase_unwrapped_deg', ...
    'phase_diff_ON_minus_OFF_deg','relativeErrorZ');

%% 8) PLOTS: EACH CELL IS ONE CURVE IN EACH STATE
for jf = 1:nF
    figure('Name',sprintf('Reflection at %g GHz',frequency_Hz(jf)/1e9));
    cellLabels = compose("Cell %d",cellParams.Cell);
    for q = 1:nConditions
        subplot(2,nConditions,q);
        plot(Tlist,Eref_amplitude_Vpm(:,:,q,jf).','-o'); grid on;
        xlabel('Temperature (deg C)'); ylabel('Eref peak (V/m)');
        title(sprintf("%s, %g GHz",conditionLabels(q),frequency_Hz(jf)/1e9));
        if q == nConditions
            legend(cellLabels,'Location','eastoutside');
        end
        subplot(2,nConditions,q+nConditions);
        plot(Tlist,Gamma_phase_unwrapped_deg(:,:,q,jf).','-o'); grid on;
        xlabel('Temperature (deg C)'); ylabel('Phase (deg)');
    end

    figure('Name',sprintf('ON minus OFF phase at %g GHz',frequency_Hz(jf)/1e9));
    for q = 1:numel(IFlist_mA)
        subplot(1,numel(IFlist_mA),q);
        plot(Tlist,phase_diff_ON_minus_OFF_deg(:,:,q,jf).','-o'); grid on;
        xlabel('Temperature (deg C)'); ylabel('ON minus OFF phase (deg)');
        title(sprintf("%s, %g GHz",conditionLabels(q+1),frequency_Hz(jf)/1e9));
    end
end

% Reconstruct incident and reflected E(t) at one reference plane.
% This is a normalized predicted RF waveform, NOT a spatial EM solver.
k0 = find(abs(Tlist-25)==min(abs(Tlist-25)),1);
d0 = 1;
[~,exampleBand] = min(abs(frequency_Hz-4.3e9));
f0 = frequency_Hz(exampleBand);
tRF = linspace(0,3/f0,1200).';
Ein = E_inc_peak*cos(2*pi*f0*tRF);
Eoff = real(Eref_phasor(d0,k0,1,exampleBand)*exp(1j*2*pi*f0*tRF));
[~,biasExample] = min(abs(IFlist_mA-10));
Eon  = real(Eref_phasor(d0,k0,1+biasExample,exampleBand)*exp(1j*2*pi*f0*tRF));
figure('Name','Example reconstructed reflected RF waveform');
plot(tRF*1e9,Ein,':',tRF*1e9,Eoff,'-',tRF*1e9,Eon,'--');
grid on; xlabel('Time (ns)'); ylabel('E field (V/m)');
legend('Incident','OFF reflected',char(conditionLabels(1+biasExample)), 'Location','best');
title(sprintf('Cell %d, T=%g C, %g GHz: normalized reflected waves',d0,Tlist(k0),f0/1e9));

fprintf('\nSweep outputs saved in %s\n',runDir);

%% LOCAL FUNCTIONS
function [Vph,Iph] = fundamental_phasors(vTS,iTS,f0,nCycles)
% Robust fundamental phasor fitting with a possible DC offset.
% For x(t) = a*cos(wt) + b*sin(wt) + c,
% the phasor referenced to cos(wt) is x_tilde = a - j*b.
    assert(isa(vTS,'timeseries') && isa(iTS,'timeseries'), ...
        'Both To Workspace blocks must use Save format: Timeseries.');
    tv = double(vTS.Time(:));  vv = double(vTS.Data(:));
    ti = double(iTS.Time(:));  ii = double(iTS.Data(:));
    assert(numel(tv)==numel(vv) && numel(ti)==numel(ii), ...
        'Expected one voltage/current sample per time entry.');
    [tv,idxV] = unique(tv,'stable'); vv = vv(idxV);
    [ti,idxI] = unique(ti,'stable'); ii = ii(idxI);

    % Simscape normally logs time-sorted samples. Sort defensively.
    [tv,iv] = sort(tv); vv = vv(iv);
    [ti,iiOrder] = sort(ti); ii = ii(iiOrder);
    tEnd = min(tv(end),ti(end));
    tStart = tEnd - nCycles/f0;
    use = (tv>=tStart) & (tv<=tEnd) & isfinite(vv);
    t = tv(use); v = vv(use);
    i = interp1(ti,ii,t,'linear');
    ok = isfinite(i);
    t = t(ok); v = v(ok); i = i(ok);
    assert(numel(t)>=100, ...
        'Insufficient final-cycle data: lower solver max step or lengthen run.');
    assert(t(end)-t(1)>=(nCycles-0.5)/f0, ...
        'Not enough steady-state cycles in output signal.');

    w = 2*pi*f0;
    A = [cos(w*t), sin(w*t), ones(size(t))];
    bv = A\v;
    bi = A\i;
    Vph = bv(1)-1j*bv(2);
    Iph = bi(1)-1j*bi(2);
    assert(abs(Iph)>1e-12, ...
        'Current phasor too small; check sensor, source, or near-open impedance.');
end
