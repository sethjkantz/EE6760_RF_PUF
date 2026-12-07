%% Check convergence of the 4.3 GHz OFF response of saved Cell 10
% Place beside RIS_Off_State.slx and the cell parameter CSV. The substrate
% helper can be beside the script, in src/, or on the MATLAB path.
root = fileparts(mfilename('fullpath'));
if isfolder(fullfile(root,'src'))
    addpath(fullfile(root,'src'));
end
csvPath = fullfile(root,'ris_master_cell_parameters(1).csv');
if ~isfile(csvPath)
    csvPath = fullfile(root,'ris_master_cell_parameters.csv');
end
cells = readtable(csvPath);
cell10 = cells(cells.Cell == 10,:);
assert(height(cell10)==1,'Expected one row for Cell 10 in %s.',csvPath);
fprintf('Using %s\n',csvPath);

f0 = 4.3e9;
wave_freq = f0;
w = 2*pi*f0;
eta0 = 376.730313668;
[Zsub,Zc_sub,tau_sub] = substrate_impedance(25,-100e-6,cell10.EpsRef,f0,cell10.Thickness_m);
Cgap_cell = cell10.Cgap_F;
Coff_cell = cell10.Coff_F;
Loff_cell = cell10.Lpin_H;
Ybranch = [1j*w*Cgap_cell, 1/(1j*w*Loff_cell + 1/(1j*w*Coff_cell)), 1/Zsub];
Yref = sum(Ybranch);
Gref = (1-eta0*Yref)/(1+eta0*Yref);
disp(table(["Gap";"PIN series LC";"Substrate";"Total"], ...
    [Ybranch(:);Yref],'VariableNames',{'Branch','CurrentPerVolt_A_per_V'}));
fprintf('Reference Zin = %.5g %+.5gj ohm. One-way substrate delay = %.6g ps.\n', ...
    real(1/Yref),imag(1/Yref),tau_sub*1e12);

model = 'RIS_Off_State';
load_system(model);
base = Simulink.SimulationInput(model);
names = {'f0','wave_freq','Cgap_cell','Coff_cell','Loff_cell','Zc_sub','tau_sub'};
values = {f0,wave_freq,Cgap_cell,Coff_cell,Loff_cell,Zc_sub,tau_sub};
for k = 1:numel(names)
    base = base.setVariable(names{k},values{k});
end

% Change one setting per run. Both windows use the same absolute phase reference.
cycles = [86 172 172];
step_ps = [2 2 1];
results = table();
for k = 1:numel(cycles)
    input = base.setModelParameter('StopTime',num2str(cycles(k)/f0,17), ...
        'MaxStep',num2str(step_ps(k)*1e-12,17));
    output = sim(input);
    vt = output.get('V_RIS_off');
    it = output.get('I_RIS_off');
    endTime = min(vt.Time(end),it.Time(end));
    assert(abs(endTime*f0-cycles(k)) < 0.5,'Logging ended before the requested stop time.');
    for window = 1:2
        t1 = endTime - (2-window)*20/f0;
        t0 = t1 - 20/f0;
        V = fitTone(vt,t0,t1,f0);
        I = fitTone(it,t0,t1,f0);
        assert(abs(V)>0,'No voltage fundamental in this window.');
        Y = I/V;
        G = (1-eta0*Y)/(1+eta0*Y);
        row = table(cycles(k),step_ps(k),window,I,V*Yref,Y,G,abs(G-Gref), ...
            100*abs(Y-Yref)/abs(Yref),'VariableNames', ...
            {'Cycles','MaxStep_ps','Window','I_A','I_expected_A','Y_S','Gamma', ...
             'GammaError','YError_pct'});
        results = [results; row]; %#ok<AGROW>
    end
end
disp(results)
fprintf('Window drift per run (absolute complex differences):\n');
disp(table(cycles(:),step_ps(:),abs(results.I_A(2:2:end)-results.I_A(1:2:end)), ...
    abs(results.Gamma(2:2:end)-results.Gamma(1:2:end)), ...
    'VariableNames',{'Cycles','MaxStep_ps','DeltaI_A','DeltaGamma'}));

function ph = fitTone(ts,t0,t1,f)
    t = double(ts.Time(:)); x = double(ts.Data(:));
    assert(numel(t)==numel(x),'Expected a scalar timeseries.');
    [t,idx] = unique(t);
    x = x(idx);
    use = t>=t0 & t<=t1 & isfinite(x);
    t = t(use); x = x(use);
    assert(numel(t)>=100 && (t(end)-t(1))*f>=19.5,'Insufficient RF waveform coverage.');
    A = [cos(2*pi*f*t),sin(2*pi*f*t),ones(size(t))];
    b = A\x;
    ph = complex(b(1),-b(2));
end
