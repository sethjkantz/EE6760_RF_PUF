V_RIS = out.V_RIS_off;
I_RIS = out.I_RIS_off;

% Extract voltage/current data
t = V_RIS.Time;
v = squeeze(V_RIS.Data);

% Interpolate current onto voltage timestamps
i = interp1(I_RIS.Time, ...
    squeeze(I_RIS.Data), t, 'linear');

% Extract final five RF cycles
f0 = 500e6;
w = 2*pi*f0;

idx = t >= (t(end) - 5/f0);

% Complex phasors
Vphasor = trapz(t(idx), ...
    v(idx).*exp(-1j*w*t(idx)));

Iphasor = trapz(t(idx), ...
    i(idx).*exp(-1j*w*t(idx)));

% RIS input impedance
Zin = Vphasor / Iphasor;

% Reflection coefficient
Z0 = 376.7303;
Gamma = (Zin - Z0)/(Zin + Z0);

fprintf('Zin = %.4f + j%.4f Ohm\n', ...
    real(Zin),imag(Zin));

fprintf('Reflection amplitude = %.6f\n',abs(Gamma));
fprintf('Reflection phase = %.4f degrees\n', ...
    rad2deg(angle(Gamma)));
