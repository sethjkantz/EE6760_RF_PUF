function R_on = diode_on_resistance(T_C, I_F_mA)
%DIODE_ON_RESISTANCE SMP1320 nominal ON-state RF series resistance in ohms.
%   R_on = diode_on_resistance(T_C, I_F_mA) uses Table 4 at 500 MHz.
%   T_C is temperature in degrees Celsius (scalar or array).
%   I_F_mA is scalar forward bias in milliamps and defaults to 10.
%   R_on has the shape of T_C. Between chart entries the model uses
%   PCHIP in temperature and linear interpolation in log10(current).
%   Applying these data at 4.3 GHz assumes the same series resistance.
%   Model the ECM's series inductance separately.

    if nargin < 2
        I_F_mA = 10;
    end
    validateattributes(T_C, {'numeric'}, {'real','finite'}, mfilename, 'T_C', 1);
    validateattributes(I_F_mA, {'numeric'}, {'real','finite','scalar','>=',0.02,'<=',100}, ...
        mfilename, 'I_F_mA', 2);

    T_data = [-55 -15 25 65 100];
    I_data = [0.02 0.10 0.3 0.5 1 10 20 100];
    % Rows follow I_data (mA), columns follow T_data (deg C).
    R_data = [
        29.6  29.2  30.8  32.0  32.7
         7.2   7.7   8.3   8.8   8.8
         3.4   3.6   3.8   4.0   4.1
         2.5   2.7   2.8   2.9   3.0
         1.7   1.8   1.9   2.0   1.9
         0.84  0.85  0.76  0.76  0.67
         0.73  0.73  0.64  0.64  0.56
         0.59  0.57  0.47  0.48  0.40
    ];

    if any(T_C(:) < T_data(1) | T_C(:) > T_data(end))
        error('diode_on_resistance:OutOfRange', ...
            'T_C must be between -55 and 100 degrees Celsius (no extrapolation).');
    end
    if isempty(T_C)
        R_on = zeros(size(T_C));
        return
    end
    % Each column below contains one temperature query at all eight currents.
    R_at_T = interp1(T_data, R_data.', double(T_C(:)), 'pchip').';
    values = interp1(log10(I_data), R_at_T, log10(double(I_F_mA)), 'linear');
    R_on = reshape(values, size(T_C));
end
