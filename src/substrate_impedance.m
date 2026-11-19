function [Zsub, Zc_sub, tau_sub, eps_r_T] = substrate_impedance(T_C, alpha_eps, eps_r_ref, f0, h)
%SUBSTRATE_IMPEDANCE Impedance of a grounded, lossless dielectric substrate.
%
%   Zsub = substrate_impedance(T_C, alpha_eps, eps_r_ref)
%   [Zsub, Zc_sub, tau_sub, eps_r_T] = ...
%       substrate_impedance(T_C, alpha_eps, eps_r_ref, f0, h)
%
% REQUIRED INPUTS
%   T_C        - Temperature in degrees Celsius (scalar or array)
%   alpha_eps  - Fractional temperature coefficient of relative
%                permittivity, in 1/degC (scalar)
%   eps_r_ref  - Relative permittivity at T_ref = 25 degC (scalar)
%
% OPTIONAL INPUTS
%   f0         - RF frequency in Hz (default: 4.3e9)
%   h          - Substrate thickness in meters (default: 3e-3)
%
% OUTPUTS
%   Zsub       - Complex grounded-substrate input impedance in ohms
%   Zc_sub     - Lossless transmission-line characteristic impedance (ohms)
%   tau_sub    - One-way propagation delay for the line (seconds)
%   eps_r_T    - Relative permittivity evaluated at T_C (dimensionless)
%
% MODEL (normal incidence, nonmagnetic homogeneous dielectric)
%   eps_r(T) = eps_r_ref * (1 + alpha_eps*(T_C - 25))
%   Zc_sub   = eta0 / sqrt(eps_r(T))
%   tau_sub  = h*sqrt(eps_r(T))/c0
%   Zsub     = 1j*Zc_sub*tan(2*pi*f0*tau_sub)
%
% IMPORTANT
%   Zsub is an RF-frequency-domain quantity, not a fixed resistor.
%   For your Simscape Transmission Line block, pass Zc_sub and tau_sub
%   into its two block parameters rather than passing Zsub directly.
%   Does not model substrate dielectric losses, dispersion, or coupling.

    if nargin < 4 || isempty(f0)
        f0 = 4.3e9; % Hz: matches current sim_ris.mlx operating frequency
    end
    if nargin < 5 || isempty(h)
        h = 3e-3;  % m: 3 mm nominal grounded slab
    end

    validateattributes(T_C, {'numeric'}, {'real','finite'}, mfilename, 'T_C', 1);
    validateattributes(alpha_eps, {'numeric'}, {'scalar','real','finite'}, mfilename, 'alpha_eps', 2);
    validateattributes(eps_r_ref, {'numeric'}, {'scalar','real','finite','positive'}, mfilename, 'eps_r_ref', 3);
    validateattributes(f0, {'numeric'}, {'scalar','real','finite','positive'}, mfilename, 'f0', 4);
    validateattributes(h, {'numeric'}, {'scalar','real','finite','positive'}, mfilename, 'h', 5);

    eta0 = 376.730313668; % Free-space wave impedance, ohms
    c0   = 299792458;     % Speed of light in vacuum, m/s
    T_ref_C = 25;         % Reference temperature, degrees Celsius

    eps_r_T = eps_r_ref .* (1 + alpha_eps .* (T_C - T_ref_C));
    if any(eps_r_T(:) <= 0)
        error('substrate_impedance:InvalidPermittivity', ...
              'eps_r(T) must remain positive at every temperature.');
    end

    Zc_sub  = eta0 ./ sqrt(eps_r_T);
    tau_sub = h .* sqrt(eps_r_T) ./ c0;
    Zsub    = 1j .* Zc_sub .* tan(2*pi*f0 .* tau_sub);
end
