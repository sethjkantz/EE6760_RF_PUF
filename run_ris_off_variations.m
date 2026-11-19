%% RIS OFF-state: device-to-device variation and temperature sweep
% Requires Simulink model RIS_Off_State with component expressions:
%   Cgap: Cgap_cell (unit F)
%   C_off_pin: Coff_cell (unit F)
%   L_off_pin: Loff_cell (unit H)
%   Zsub Transmission Line characteristic impedance: Zc_sub (unit Ohm)
%   Zsub Transmission Line delay: tau_sub (unit s)
% Requires two To Workspace blocks, named V_RIS and I_RIS,
% each logging Timeseries, with Single simulation output enabled.
%
% The Current Sensor must measure current INTO the RIS network,
% after the source series resistor. The Voltage Sensor must measure
% across the RIS network, not the source resistor.

clearvars;
clc;
rng(42);                      % Repeatable device variations

modelName = 'RIS_Off_State';
load_system(modelName);

%% 1. Run settings
Ncells = 2; % 10;                 % For first test, try 2 or 3
Tlist = [25 65]; %[-55 -15 25 65 100]; % Degrees Celsius
f0 = 4.3e9;%500e6;                 % Must match AC voltage source frequency
wave_freq = f0;
w = 2*pi*f0;
stopTime = '20e-9';          % 20 ns = 10 periods at 500 MHz
cyclesToAnalyze = 5;        % Analyze the final 5 RF cycles

% Reference quantities for the effective surface-impedance model
c = 299792458;              % m/s
eta0 = 376.7303;            % Ohms (free-space plane-wave impedance)
Tref = 25;                  % Degrees Celsius

% DEMONSTRATION ASSUMPTION ONLY: replace with a defensible
% substrate permittivity temperature coefficient, in 1/degC.
% Set to zero to test fixed-temperature substrate behavior.
alpha_eps = 50e-6;

%% 2. Nominal component values (SI units)
Cgap0 = 0.1e-12;            % F
Coff0 = 0.22e-12;           % F
Loff0 = 0.7e-9;             % H
epsRef0 = 2.65;             % Relative permittivity at 25 C (example)
h0 = 3e-3;                 % Substrate thickness (m)

%% 3. Create Ncells physical specimens with FIXED random deviations
% Uniform, bounded variation; illustration, NOT measured tolerances.
varFactor = @(tol) 1 + tol*(2*rand(Ncells,1) - 1);

cellParams.Cgap = Cgap0 * varFactor(0.05);  % +/-5%
cellParams.Coff = Coff0 * varFactor(0.05);  % +/-5%
cellParams.Loff = Loff0 * varFactor(0.05);  % +/-5%
cellParams.epsRef = epsRef0 * varFactor(0.02); % +/-2%
cellParams.h = h0 * varFactor(0.01);       % +/-1%

nT = numel(Tlist);
ZinSim = complex(nan(Ncells,nT));
GammaSim = complex(nan(Ncells,nT));
ZinTheory = complex(nan(Ncells,nT));

%% 4. Simulate each cell at every temperature
for d = 1:Ncells
    for k = 1:nT
        T = Tlist(k);

        % Temperature-dependent dielectric constant of this one cell
        epsT = cellParams.epsRef(d) * (1 + alpha_eps*(T-Tref));
        assert(epsT > 0, 'Relative permittivity must be positive.');

        % Short-circuited, lossless line equivalent substrate model
        Zc = eta0/sqrt(epsT);
        tau = cellParams.h(d)*sqrt(epsT)/c;

        % Override variables for JUST this simulation
        simIn = Simulink.SimulationInput(modelName);
        simIn = simIn.setVariable('Cgap_cell', cellParams.Cgap(d));
        simIn = simIn.setVariable('Coff_cell', cellParams.Coff(d));
        simIn = simIn.setVariable('Loff_cell', cellParams.Loff(d));
        simIn = simIn.setVariable('Zc_sub', Zc);
        simIn = simIn.setVariable('tau_sub', tau);
        simIn = simIn.setModelParameter('StopTime',stopTime);

        simOut = sim(simIn);
        %disp(simOut)
        %disp(who(simOut))

        vTS = simOut.get('V_RIS_off');
        iTS = simOut.get('I_RIS_off');
        assert(isa(vTS,'timeseries') && isa(iTS,'timeseries'), ...
               'Both To Workspace blocks must save as Timeseries.');

        % Convert logged timeseries to aligned column vectors
        tv = double(vTS.Time(:));
        vv = double(vTS.Data(:));
        ti = double(iTS.Time(:));
        ii = double(iTS.Data(:));

        % Handle duplicate timestamps, if any
        [ti, keep] = unique(ti,'stable');
        ii = ii(keep);
        currentAtVoltageTimes = interp1(ti,ii,tv,'linear');

        % Use only the last 5 full RF cycles
        use = tv >= (tv(end)-cyclesToAnalyze/f0) & ...
              isfinite(vv) & isfinite(currentAtVoltageTimes);
        assert(nnz(use)>50, 'Not enough waveform samples; reduce max step size.');
        t = tv(use);
        v = vv(use);
        i = currentAtVoltageTimes(use);

        % Extract complex fundamental-frequency phasors
        basis = exp(-1j*w*t);
        Vph = trapz(t, v.*basis);
        Iph = trapz(t, i.*basis);
        assert(abs(Iph)>1e-18, 'Current phasor is too small to divide.');

        ZinSim(d,k) = Vph/Iph;
        GammaSim(d,k) = (ZinSim(d,k)-eta0)/(ZinSim(d,k)+eta0);

        % Independent equation-based validation at 500 MHz
        Zsub = 1j*Zc*tan(w*tau);
        Zpin = 1j*w*cellParams.Loff(d) + ...
               1/(1j*w*cellParams.Coff(d));
        Ygap = 1j*w*cellParams.Cgap(d);
        ZinTheory(d,k) = 1/(1/Zsub + 1/Zpin + Ygap);

        fprintf('Cell %02d/%02d, T=%+4.0f C: |Gamma|=%.6f, phase=%+.4f deg\n', ...
            d,Ncells,T,abs(GammaSim(d,k)),rad2deg(angle(GammaSim(d,k))));
    end
end

%% 5. Store numerical results, plots, and input parameters
phaseDeg = rad2deg(unwrap(angle(GammaSim),[],2));
amp = abs(GammaSim);
relErr = abs(ZinSim - ZinTheory)./abs(ZinTheory);
fprintf('\nMedian relative impedance discrepancy vs equation: %.4g%%\n', ...
        100*median(relErr(:),'omitnan'));

[dGrid,tGrid] = ndgrid((1:Ncells)', Tlist);
results = table(dGrid(:),tGrid(:),real(ZinSim(:)),imag(ZinSim(:)), ...
    real(GammaSim(:)),imag(GammaSim(:)),amp(:),phaseDeg(:), ...
    'VariableNames',{'Cell','Temperature_C','Zin_real_Ohm', ...
     'Zin_imag_Ohm','Gamma_real','Gamma_imag', ...
     'Gamma_magnitude','Gamma_phase_unwrapped_deg'});

writetable(results,'ris_off_sweep_results.csv');
save('ris_off_sweep_results.mat','cellParams','Tlist','ZinSim', ...
     'GammaSim','ZinTheory','results','alpha_eps','f0');

figure('Name','RIS OFF-state: cell and temperature sweep');
subplot(2,1,1);
plot(Tlist, amp.', '-o','LineWidth',1.1);
xlabel('Temperature (deg C)');
ylabel('|Gamma|');
title('OFF-state reflection magnitude');
grid on;

subplot(2,1,2);
plot(Tlist, phaseDeg.', '-o','LineWidth',1.1);
xlabel('Temperature (deg C)');
ylabel('Phase (degrees, unwrapped)');
title('OFF-state reflection phase');
grid on;

fprintf('\nSaved ris_off_sweep_results.csv and ris_off_sweep_results.mat\n');
