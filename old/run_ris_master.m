%% run_ris_master.m
% RIS unit-cell Monte Carlo temperature sweep: OFF + ON
%
% REQUIRES (same folder or MATLAB path):
%   substrate_impedance.m
%   diode_on_resistance.m
%   RIS_Off_State.slx
%   RIS_On_State.slx
%
% EXPECTED BLOCK PARAMETERS (numeric variables, with SI units):
% RIS_Off_State: Cgap_cell [F], Coff_cell [F], Loff_cell [H],
%                Zc_sub [Ohm], tau_sub [s]
%   To Workspace names: V_RIS_off, I_RIS_off (Timeseries)
% RIS_On_State:  Cgap_cell [F], Ron_cell [Ohm], Lon_cell [H],
%                Zc_sub [Ohm], tau_sub [s]
%   To Workspace names: V_RIS_on, I_RIS_on (Timeseries)
%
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
%   - PIN resistance data: IF = 10 mA, measured at 500 MHz. Applying them
%     at f0=4.3 GHz is an unvalidated frequency extrapolation.
%   - Tolerances and dielectric temperature coefficient are assumptions,
%     not verified manufacturing or material data.

clearvars;
clc;
rng(42, 'twister');   % Reproducible, fixed manufacturing differences

%% 1) USER SETTINGS
Ncells = 10;                       % Debug with 2 first
Tlist = [-55 -15 25 65 100];     % Debug with [25 65] first (deg C)
f0 = 4.3e9;                       % Hz; BOTH model sources must match
wave_freq = f0;
alpha_eps = -100e-6;              % 1/deg C; illustrative value
runSimscape = true;               % false = very fast analytical-only test
stopTime_s = 20e-9;               % 86 RF periods at 4.3 GHz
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
writetable(cellParams,'ris_master_cell_parameters.csv');

%% 3) PREPARE MODELS AND RESULTS
if runSimscape
    for s = 1:2
        assert(bdIsLoaded(modelNames{s}) || ~isempty(which([modelNames{s} '.slx'])), ...
            'Could not find model %s.slx on MATLAB path.',modelNames{s});
        load_system(modelNames{s});
    end
end

nT = numel(Tlist);
ZinTheory = complex(nan(Ncells,nT,2));
GammaTheory = complex(nan(Ncells,nT,2));
ZinMeasured = complex(nan(Ncells,nT,2));
GammaMeasured = complex(nan(Ncells,nT,2));
RonUsed = nan(Ncells,nT);        % OFF left NaN by design
epsUsed = nan(Ncells,nT);

%% 4) SIMULATE EACH PHYSICAL CELL IN BOTH STATES AT ALL TEMPERATURES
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
        Ron_cell = diode_on_resistance(T_C)*cellParams.RonScale(d);
        RonUsed(d,k) = Ron_cell;
        epsUsed(d,k) = eps_r_T;

        % Analytical frequency-domain reference: three parallel branches.
        w = 2*pi*f0;
        Zpin = [1j*w*Lpin_cell + 1/(1j*w*Coff_cell), ...
                Ron_cell + 1j*w*Lpin_cell];

        for s = 1:2   % 1 = OFF, 2 = ON
            Ytotal = 1/Zsub + 1j*w*Cgap_cell + 1/Zpin(s);
            ZinTheory(d,k,s) = 1/Ytotal;
            GammaTheory(d,k,s) = (ZinTheory(d,k,s)-eta0) / ...
                                  (ZinTheory(d,k,s)+eta0);

            if runSimscape
                simIn = Simulink.SimulationInput(modelNames{s});
                simIn = simIn.setVariable('Cgap_cell',Cgap_cell);
                simIn = simIn.setVariable('Zc_sub',Zc_sub);
                simIn = simIn.setVariable('tau_sub',tau_sub);
                % If your source frequency is a block variable named f0,
                % this will update it as well. If the source is set to a
                % literal frequency, manually verify it matches this f0.
                simIn = simIn.setVariable('f0',f0);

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
                ZinMeasured(d,k,s) = Vphasor/Iphasor;
                GammaMeasured(d,k,s) = (ZinMeasured(d,k,s)-eta0) / ...
                                        (ZinMeasured(d,k,s)+eta0);
            end

            % Display measured value when available; otherwise theory.
            if runSimscape
                G = GammaMeasured(d,k,s);
            else
                G = GammaTheory(d,k,s);
            end
            fprintf('Cell %02d/%02d | T=%+4.0f C | %3s | |Gamma|=%.6f | phase=%+8.3f deg\n', ...
                d,Ncells,T_C,stateNames{s},abs(G),rad2deg(angle(G)));
        end
    end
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
Eref_phasor = E_inc_peak * Gamma;
Eref_amplitude_Vpm = abs(Eref_phasor);
Gamma_magnitude = abs(Gamma);
Gamma_phase_wrapped_deg = rad2deg(angle(Gamma));
Gamma_phase_unwrapped_deg = rad2deg(unwrap(angle(Gamma),[],2));

% Signed circular phase shift ON minus OFF, in [-180,180] degrees.
phase_diff_ON_minus_OFF_deg = rad2deg(angle( ...
    Gamma(:,:,2).*conj(Gamma(:,:,1))));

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
    relativeErrorZ = nan(Ncells,nT,2);
end

%% 7) EXPORT ONE ROW PER CELL / TEMPERATURE / STATE
results = table();
for d = 1:Ncells
    for k = 1:nT
        for s = 1:2
            results = [results; table( ...
                d, Tlist(k), string(stateNames{s}), ...
                cellParams.Cgap_F(d), cellParams.Lpin_H(d), ...
                epsUsed(d,k), ...
                ternary_on_resistance(s,RonUsed(d,k)), ...
                real(Zin(d,k,s)),imag(Zin(d,k,s)), ...
                real(Gamma(d,k,s)),imag(Gamma(d,k,s)), ...
                Gamma_magnitude(d,k,s),Gamma_phase_wrapped_deg(d,k,s), ...
                Gamma_phase_unwrapped_deg(d,k,s), ...
                Eref_amplitude_Vpm(d,k,s), ...
                real(GammaTheory(d,k,s)),imag(GammaTheory(d,k,s)), ...
                relativeErrorZ(d,k,s), ...
                'VariableNames',{'Cell','Temperature_C','State', ...
                 'Cgap_F','Lpin_H','EpsilonR','Ron_Ohm', ...
                 'Zin_real_Ohm','Zin_imag_Ohm', ...
                 'Gamma_real','Gamma_imag','Gamma_mag', ...
                 'Gamma_phase_deg','Gamma_phase_unwrapped_deg', ...
                 'Eref_peak_V_per_m','Gamma_theory_real','Gamma_theory_imag', ...
                 'RelativeZError'})]; %#ok<AGROW>
        end
    end
end

writetable(results,'ris_master_results.csv');
save('ris_master_results.mat', 'cellParams','results','Tlist', ...
    'f0','alpha_eps','eta0','E_inc_peak','Zin','Gamma', ...
    'ZinTheory','GammaTheory','ZinMeasured','GammaMeasured', ...
    'RonUsed','epsUsed','Eref_phasor','Eref_amplitude_Vpm', ...
    'Gamma_phase_wrapped_deg','Gamma_phase_unwrapped_deg', ...
    'phase_diff_ON_minus_OFF_deg','relativeErrorZ');

%% 8) PLOTS: EACH CELL IS ONE CURVE IN EACH STATE
figure('Name','RIS reflected wave amplitude and phase vs temperature');
for s = 1:2
    subplot(2,2,s);
    plot(Tlist, Eref_amplitude_Vpm(:,:,s).','-o'); grid on;
    xlabel('Temperature (deg C)'); ylabel('Eref peak (V/m)');
    title([stateNames{s} ': reflected amplitude']);

    subplot(2,2,2+s);
    plot(Tlist, Gamma_phase_unwrapped_deg(:,:,s).','-o'); grid on;
    xlabel('Temperature (deg C)'); ylabel('Phase (deg, unwrapped)');
    title([stateNames{s} ': reflection phase']);
end

figure('Name','ON minus OFF phase difference vs temperature');
plot(Tlist,phase_diff_ON_minus_OFF_deg.','-o'); grid on;
xlabel('Temperature (deg C)'); ylabel('ON minus OFF phase (deg)');
title('Circular phase separation per cell');

% Reconstruct incident and reflected E(t) at one reference plane.
% This is a normalized predicted RF waveform, NOT a spatial EM solver.
k0 = find(abs(Tlist-25)==min(abs(Tlist-25)),1);
d0 = 1;
tRF = linspace(0,3/f0,1200).';
Ein = E_inc_peak*cos(2*pi*f0*tRF);
Eoff = real(Eref_phasor(d0,k0,1)*exp(1j*2*pi*f0*tRF));
Eon  = real(Eref_phasor(d0,k0,2)*exp(1j*2*pi*f0*tRF));
figure('Name','Example reconstructed reflected RF waveform');
plot(tRF*1e9,Ein,':',tRF*1e9,Eoff,'-',tRF*1e9,Eon,'--');
grid on; xlabel('Time (ns)'); ylabel('E field (V/m)');
legend('Incident','OFF reflected','ON reflected','Location','best');
title(sprintf('Cell %d, T=%g C: normalized reflected waves',d0,Tlist(k0)));

fprintf('\nSaved ris_master_cell_parameters.csv, ris_master_results.csv, ris_master_results.mat\n');

%% LOCAL FUNCTIONS
function R = ternary_on_resistance(stateIndex, resistance)
% Store NaN in output table for OFF state (no ON resistor in that branch).
    if stateIndex == 2
        R = resistance;
    else
        R = NaN;
    end
end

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
