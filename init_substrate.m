

% Temperature in Celsius
if ~exist('T_C','var')
    T_C = 25;
end

% wave form (in hz)
wave_freq = 4.3e9;

% Physical constants
c = 299792458;          % Speed of light (m/s)
eta0 = 376.7303;        % Free-space impedance (Ohm)

% Substrate parameters
h = 3e-3;               % Thickness (3 mm)
eps_r_ref = 2.65;       % Example relative permittivity at 25 C
T_ref = 25;             % Reference temperature (C)
alpha_eps = 0.001;         % Replace with material coefficient (1/C)

% Temperature-dependent dielectric constant
eps_r_T = eps_r_ref * ...
    (1 + alpha_eps*(T_C - T_ref));

% Transmission line parameters
Zc_sub = eta0 / sqrt(eps_r_T);
tau_sub = h * sqrt(eps_r_T) / c;

% Verify calculated substrate impedance at 500 MHz
f0 = 500e6;
omega = 2*pi*f0;

Zsub = 1j * Zc_sub * tan(omega*tau_sub);

fprintf('Temperature: %.1f C\n',T_C);
fprintf('Relative permittivity: %.6f\n',eps_r_T);
fprintf('Characteristic impedance: %.4f Ohm\n',Zc_sub);
fprintf('Propagation delay: %.4e s\n',tau_sub);
fprintf('Zsub at 500 MHz: %.4f + j%.4f Ohm\n', ...
        real(Zsub),imag(Zsub));
