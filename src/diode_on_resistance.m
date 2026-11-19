function R_on = diode_on_resistance(T_C)
%DIODE_ON_RESISTANCE SMP1320 series ON-state RF resistance vs temperature.
%
%   R_on = diode_on_resistance(T_C)
%
% INPUT
%   T_C  - Temperature in degrees Celsius (scalar or array)
%
% OUTPUT
%   R_on - Nominal ON-state series resistance in ohms (same shape as T_C)
%
% SOURCE
%   Supplied Skyworks SMP1320 series resistance table at 500 MHz,
%   with fixed forward-bias current I_F = 10 mA:
%       Temperature (degC):  -55   -15   25    65    100
%       Resistance (ohms):  0.84  0.85  0.76  0.76  0.67
%
% Uses PCHIP (shape-preserving piecewise cubic interpolation), matching
% the existing sim_ris.mlx implementation. No extrapolation is permitted.
% This models resistance only; total ON diode impedance additionally has
% the series 0.7 nH inductance from the user's ECM. Using 500 MHz resistance
% data at 4.3 GHz is an assumption, not a measured frequency-dependent fit.

    validateattributes(T_C, {'numeric'}, {'real','finite'}, mfilename, 'T_C', 1);

    T_data = [-55 -15 25 65 100];
    R_data = [0.84 0.85 0.76 0.76 0.67]; % ohms at I_F = 10 mA

    if any(T_C(:) < T_data(1) | T_C(:) > T_data(end))
        error('diode_on_resistance:OutOfRange', ...
            'T_C must be between -55 and 100 degrees Celsius (no extrapolation).');
    end

    R_on = interp1(T_data, R_data, T_C, 'pchip');
end
