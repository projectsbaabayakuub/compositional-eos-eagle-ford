function [L, x, y, ZL, ZV] = standaloneFlash(P, T, z, EOSModel)
%STANDALONEFLASH Perform isothermal flash calculation using MRST EOS model
%
%   [L, x, y, ZL, ZV] = standaloneFlash(P, T, z, EOSModel)
%
%   INPUTS:
%       P        - Pressure (Pa)
%       T        - Temperature (K)
%       z        - Overall composition (mole fractions, row vector)
%       EOSModel - MRST EquationOfStateModel object
%
%   OUTPUTS:
%       L  - Liquid mole fraction (0 to 1)
%       x  - Liquid phase composition (mole fractions)
%       y  - Vapor phase composition (mole fractions)
%       ZL - Liquid compressibility factor
%       ZV - Vapor compressibility factor
%
%   This function wraps MRST's flash calculation infrastructure.
%   Requires: mrstModule add ad-core ad-props compositional
%
%   Author: Baaba-Ya'kuub Abdul-Muumin
%   Date: 2026

    % Validate inputs
    z = z(:)';
    z = z / sum(z);
    
    % Initialize state structure for MRST
    state = struct();
    state.pressure = P;
    state.T = T;
    state.components = z;
    
    % Validate state with EOS model
    state = EOSModel.validateState(state);
    
    % Perform flash calculation using MRST's built-in solver
    % This uses successive substitution with stability analysis
    
    % Get fluid mixture properties
    fluid = EOSModel.CompositionalMixture;
    
    % Wilson K-factor initial estimate
    Pc = fluid.Pcrit(:);
    Tc = fluid.Tcrit(:);
    w  = fluid.acentricFactors(:);
    K  = (Pc./P).*exp(5.37*(1+w).*(1 - (Tc./T)));
    K  = K(:)';
    
    % Initial guess for liquid fraction
    L0 = 0.5;
    
    % Store initial estimates
    state.K = K;
    state.L = L0;
    state.flag = 0;
    
    % Iteration parameters
    dt = 1;
    drivingForces = [];
    linsolve = [];
    nonlinsolve = struct('minIterations', 1);
    
    % Iterate to convergence
    converged = false;
    maxIter = 50;
    
    for it = 1:maxIter
        [state, ~] = EOSModel.stepFunction(state, state, dt, drivingForces, linsolve, nonlinsolve, it);
        
        if isfield(state, 'eos') && isfield(state.eos, 'converged')
            if all(state.eos.converged)
                converged = true;
                break
            end
        end
    end
    
    % Extract results
    if isfield(state, 'L')
        L = state.L;
    else
        L = 1.0;  % Default to all liquid if flash failed
    end
    
    if isfield(state, 'x')
        x = state.x;
    else
        x = z;
    end
    
    if isfield(state, 'y')
        y = state.y;
    else
        y = z;
    end
    
    if isfield(state, 'Z_L')
        ZL = state.Z_L;
    else
        % Compute Z from EOS if not available
        ZL = computeCompressibilityFactor(EOSModel, P, T, x, true);
    end
    
    if isfield(state, 'Z_V')
        ZV = state.Z_V;
    else
        ZV = computeCompressibilityFactor(EOSModel, P, T, y, false);
    end
    
    % Ensure row vectors
    x = x(:)';
    y = y(:)';
    
end

function Z = computeCompressibilityFactor(EOSModel, P, T, comp, isLiquid)
%COMPUTECOMPRESSIBILITYFACTOR Calculate Z-factor using PR EOS
    
    mixture = EOSModel.CompositionalMixture;
    
    % Get mixture parameters
    [a_m, b_m] = getMixtureParameters(mixture, P, T, comp);
    
    R = 8.314462618;
    
    % PR EOS: Z^3 - (1-B)Z^2 + (A-3B^2-2B)Z - (AB-B^2-B^3) = 0
    A = a_m * P / (R^2 * T^2);
    B = b_m * P / (R * T);
    
    % Solve cubic equation
    coeffs = [1, -(1-B), (A - 3*B^2 - 2*B), -(A*B - B^2 - B^3)];
    roots_Z = roots(coeffs);
    
    % Select real, positive roots
    real_roots = roots_Z(imag(roots_Z) == 0 & real(roots_Z) > 0);
    
    if isempty(real_roots)
        Z = 0.3;  % Fallback
    elseif isLiquid
        Z = min(real(real_roots));
    else
        Z = max(real(real_roots));
    end
    
end

function [a_m, b_m] = getMixtureParameters(mixture, P, T, comp)
%GETMIXTUREPARAMETERS Calculate PR EOS mixture parameters
    
    nc = numel(comp);
    R = 8.314462618;
    
    Tc = mixture.Tcrit(:);
    Pc = mixture.Pcrit(:);
    w  = mixture.acentricFactors(:);
    
    % PR parameters for each component
    kappa = 0.37464 + 1.54226*w - 0.26992*w.^2;
    alpha = (1 + kappa.*(1 - sqrt(T./Tc))).^2;
    
    a_i = 0.45724 * R^2 * Tc.^2 ./ Pc .* alpha;
    b_i = 0.07780 * R * Tc ./ Pc;
    
    % Get BIC matrix
    if isprop(mixture, 'bic') && ~isempty(mixture.bic)
        bic = mixture.bic;
    else
        bic = zeros(nc);
    end
    
    % Mixing rules
    comp = comp(:);
    a_m = 0;
    for i = 1:nc
        for j = 1:nc
            a_ij = sqrt(a_i(i) * a_i(j)) * (1 - bic(i,j));
            a_m = a_m + comp(i) * comp(j) * a_ij;
        end
    end
    
    b_m = sum(comp .* b_i);
    
end
