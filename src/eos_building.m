%% ============================================================
% FINAL: Build compositional EOS (NO tuning) + print Pb/GOR/Bo/API/rhoST
%
% LOCKED / FINAL KNOBS:
%   alpha(C1)     = 1.35
%   Dc1h          = -0.12929687  (added to C1-heavy BICs for heavies 12:14)
%   mMW(12:14)    = 1.169        (C11+, C15+, C20+ MW multipliers)
%   volumeShift   = opt=2 with s* = -0.462500 for c12=c13=c14
%
% Output:
%   Pb (psia), GOR (scf/STB), Bo (RB/STB), rhoST (g/cc), API
%
% REQUIREMENTS:
%   mrstModule add ad-core ad-props compositional
%   standaloneFlash(P,T,z,EOSModel) must exist on your path
%% ============================================================

clear; clc;
mrstModule add ad-core ad-props compositional

%% -------------------------
% Settings / Targets (only for printing)
%% -------------------------
T_res      = (260 - 32)*5/9 + 273.15;   % K
P_initPb   = 20000*psia;                % psia -> Pa internally

% Stock tank conditions
Psc = 14.7*psia;
Tsc = (60-32)*5/9 + 273.15;

% Pb scan settings
nScanPb = 80;

%% -------------------------
% Locked knobs
%% -------------------------
alpha_lock = 1.35;
Dc_lock    = -0.12929687;

mMW_vec = ones(1,14);
mMW_vec(12:14) = 1.169;          % C11+, C15+, C20+

optShift = 2;                     % opt=2 => c12=c13=c14=s
sShift   = -0.462500;             % m3/mol (as you solved)

fprintf('LOCKED KNOBS:\n');
fprintf('  alpha(C1)  = %.8f\n', alpha_lock);
fprintf('  Dc1h       = %+0.8f\n', Dc_lock);
fprintf('  mMW(12:14) = %.6f\n', mMW_vec(12));
fprintf('  volShift   = opt=%d, s=%+.6f (c12=c13=c14=s)\n\n', optShift, sShift);

%% -------------------------
% Base composition (14 comp)
%% -------------------------
names14 = {'C1','N2','C2','C3','CO2','iC4','nC4','iC5','nC5','nC6','C7+','C11+','C15+','C20+'};

z0 = [47.929, 0.112, 6.284, 4.598, 1.960, 1.285, 2.874, 1.431, 1.601, 2.936, ...
      10.350, 8.078, 6.379, 4.186]/100;
z0 = z0./sum(z0);
z0 = z0(:)';

% Apply alpha on C1 only, renormalize
iC1 = 1;
z = z0;
z(iC1) = alpha_lock*z(iC1);
z = z./sum(z);

%% -------------------------
% Build EOS + set volume shift
% --- Build UN-SHIFTED EOS (for Pb, ST flash -> rhoST/API/GOR locked)
[EOS_un, fluid0, Ppar] = buildEOS_with_Dc1h_MW(Dc_lock, mMW_vec);

fprintf('\nParachor vector used (order names14):\n');
disp(Ppar);

EOS_un = ensureVolumeShiftCapable(EOS_un);
EOS_un.PropertyModel.volumeShift = zeros(1,14);

% --- Build SHIFTED EOS (for rhoLsat only -> Bo tuning)
[EOS_sh, ~, ~] = buildEOS_with_Dc1h_MW(Dc_lock, mMW_vec);
EOS_sh = ensureVolumeShiftCapable(EOS_sh);
EOS_sh = applyVolumeShift_pattern(EOS_sh, 2, -0.462500);  % opt=2, s*

%% -------------------------
% Compute properties ONCE (no tuning)
%% -------------------------
props = computePropsLocked(EOS_un, EOS_sh, fluid0, z, T_res, P_initPb, nScanPb, Psc, Tsc);

fprintf('\n=== FINAL EOS (NO TUNING) RESULTS ===\n');
fprintf('Pb    = %.2f psia\n', props.Pb/psia);
fprintf('GOR   = %.2f scf/STB\n', props.GOR);
fprintf('Bo    = %.4f RB/STB\n', props.Bo);
fprintf('rhoST = %.6f g/cc\n', props.rhoST_gcc);
fprintf('API   = %.3f\n', props.API);

%% ============================================================
% Local functions
%% ============================================================
function props = computePropsLocked(EOS_un, EOS_sh, fluid, z, T_res, P_initPb, nScanPb, Psc, Tsc)

    % 1) Pb from UN-SHIFTED EOS
    Pb = findPb_standalone(EOS_un, T_res, z, P_initPb, 5*psia, nScanPb);

    % 2) Sat liquid just below Pb (UN-SHIFTED)
    P_sat = max(Pb - 1*psia, 14.7*psia);
    [~, xsat] = standaloneFlash(P_sat, T_res, z, EOS_un);

    % 3) Stock-tank flash on xsat (UN-SHIFTED) -> locks rhoST/API and GOR
    [Lsc, xST, ~, rhoL_ST, ~, okST] = robustFlash2P_chooseMaxL(EOS_un, fluid, Psc, Tsc, xsat);
    if ~okST || ~(Lsc > 0 && Lsc < 1)
        error('Stock-tank flash failed / no valid 2-phase at ST conditions.');
    end

    % 4) Reservoir liquid density at saturation:
    %    - get xL,ZL from UN-SHIFTED flash (phase eq)
    %    - compute density using SHIFTED EOS (volume correction only)
    [~, xL, ~, ZL, ~] = standaloneFlash(P_sat, T_res, z, EOS_un);
    rhoLsat_shift = EOS_sh.PropertyModel.computeDensity(EOS_sh, P_sat, xL, ZL, T_res, true);

    % 5) GOR + Bo (same bookkeeping you used)
    R = 8.314462618;
    nFeed = 1.0;
    nG = (1 - Lsc)*nFeed;
    nL = Lsc*nFeed;

    Vg_m3  = nG * R * Tsc / Psc;
    scf    = Vg_m3 * 35.3146667;

    MW_ST = sum(xST .* fluid.molarMass);   % kg/mol
    mL_ST = nL * MW_ST;                    % kg

    Vo_ST_m3 = mL_ST / rhoL_ST;
    STB      = Vo_ST_m3 / 0.1589872949;

    if STB <= 0
        GOR = nan; Bo = nan;
    else
        GOR = scf / STB;
        Vres_m3 = mL_ST / rhoLsat_shift;
        Bo = Vres_m3 / Vo_ST_m3;
    end

    rhoST_gcc = rhoL_ST/1000; % kg/m3 -> g/cc
    rhoW = 0.999016;
    SG = rhoST_gcc / rhoW;
    API = 141.5/SG - 131.5;

    props = struct('Pb',Pb,'GOR',GOR,'Bo',Bo,'API',API,'rhoST_gcc',rhoST_gcc);
end

function EOSModel = ensureVolumeShiftCapable(EOSModel)
    if isempty(EOSModel.PropertyModel) || ~isprop(EOSModel.PropertyModel,'volumeShift')
        EOSModel.PropertyModel = CompositionalPropertyModel(EOSModel.CompositionalMixture);
    end
end

function EOSModel = applyVolumeShift_pattern(EOSModel, opt, s)
    % opt=1: shift C15+ and C20+ together (c13=c14=s)
    % opt=2: shift C11+, C15+, C20+ together (c12=c13=c14=s)
    EOSModel = ensureVolumeShiftCapable(EOSModel);

    ncomp = numel(EOSModel.CompositionalMixture.names);
    c = zeros(1, ncomp);

    if opt == 1
        c(13) = s;  % C15+
        c(14) = s;  % C20+
    elseif opt == 2
        c(12) = s;  % C11+
        c(13) = s;  % C15+
        c(14) = s;  % C20+
    else
        error('Unknown opt. Use opt=1 or opt=2.');
    end

    EOSModel.PropertyModel.volumeShift = c;
end

function props = computePropsOnce(EOS, fluid, z, T_res, P_initPb, nScanPb, Psc, Tsc)

    % --- Pb (phase behavior; volumeShift should not change fugacity in your workflow)
    Pb = findPb_standalone(EOS, T_res, z, P_initPb, 5*psia, nScanPb);

    % Saturated liquid just below Pb
    P_sat = max(Pb - 1*psia, 14.7*psia);
    [~, xsat] = standaloneFlash(P_sat, T_res, z, EOS); % reservoir liquid composition

    % Stock-tank flash on reservoir liquid composition
    [Lsc, xST, ~, rhoL_ST, ~, okST] = robustFlash2P_chooseMaxL(EOS, fluid, Psc, Tsc, xsat);
    if ~okST || ~(Lsc > 0 && Lsc < 1)
        error('Stock-tank flash failed / no valid 2-phase at ST conditions.');
    end

    % Reservoir liquid density at saturation (this is where volumeShift affects Bo)
    [~, xL, ~, ZL, ~] = standaloneFlash(P_sat, T_res, z, EOS);
    rhoLsat = EOS.PropertyModel.computeDensity(EOS, P_sat, xL, ZL, T_res, true);

    % --- GOR + Bo from simple material-balance style volumes
    R = 8.314462618;     % J/mol/K
    nFeed = 1.0;         % 1 mol feed basis at ST flash stage
    nG = (1 - Lsc)*nFeed;
    nL = Lsc*nFeed;

    Vg_m3  = nG * R * Tsc / Psc;
    scf    = Vg_m3 * 35.3146667;

    MW_ST = sum(xST .* fluid.molarMass);   % kg/mol
    mL_ST = nL * MW_ST;                    % kg

    Vo_ST_m3 = mL_ST / rhoL_ST;
    STB      = Vo_ST_m3 / 0.1589872949;

    if STB <= 0
        GOR = nan; Bo = nan;
    else
        GOR = scf / STB;
        Vres_m3 = mL_ST / rhoLsat;
        Bo = Vres_m3 / Vo_ST_m3;
    end

    rhoST_gcc = rhoL_ST/1000; % kg/m3 -> g/cc
    rhoW = 0.999016;          % g/cc at 60F approx
    SG = rhoST_gcc / rhoW;
    API = 141.5/SG - 131.5;

    props = struct('Pb',Pb,'GOR',GOR,'Bo',Bo,'API',API,'rhoST_gcc',rhoST_gcc);
end

function [EOSModel, fluid, Ppar] = buildEOS_with_Dc1h_MW(D_c1h, mMW_vec)
    if nargin < 2 || isempty(mMW_vec), mMW_vec = ones(1,14); end

    names14 = {'C1','N2','C2','C3','CO2','iC4','nC4','iC5','nC5','nC6','C7+','C11+','C15+','C20+'};

    T_c = [343.08, 227.16, 549.969, 665.97, 547.56, 734.08, 759.208, 828.72, 845.64, 913.50, ...
           1053.25, 1332.522, 1368.36, 1440.00].*Rankine();

    P_c = [667.1961, 492.3143, 721.99, 615.76, 1069.865, 527.9, 546.46, 490.028, 487.127, 437.814, ...
           363.34, 257.9139, 217.5566, 139.36].*psia;

    mw  = [16.04, 28.01, 30.433, 44.097, 44.01, 58.12, 58.124, 72.15, 72.15, 86.178, ...
           120.562, 267.15, 240.0, 323.0]./1000;   % kg/mol
    mw = mw .* mMW_vec(:)';

    acc = [0.008, 0.040, 0.1028, 0.1520, 0.225, 0.186, 0.1894, 0.2274, 0.25103, 0.2985, ...
           0.507, 0.6716, 0.800, 1.0159];

    Zc_light = 0.27; Zc_heavy = 0.18;
    Zc = [Zc_light*ones(1,10), Zc_heavy*ones(1,4)];
    R  = 8.314462618;
    V_c = Zc .* R .* T_c ./ P_c;

    fluid = CompositionalMixture(names14, T_c, P_c, V_c, acc, mw);

    % -------------------------
    % Parachor values (for IFT / ParachorModel usage)
    % Order must match names14:
    % {'C1','N2','C2','C3','CO2','iC4','nC4','iC5','nC5','nC6','C7+','C11+','C15+','C20+'}
    % -------------------------
    P = nan(1, numel(names14));
    
    % From your table (non-plus)
    P(1)  = 77.0;    % C1
    P(2)  = 41.0;    % N2
    P(3)  = 108.0;   % C2
    P(4)  = 150.3;   % C3
    P(5)  = 78.0;    % CO2
    P(6)  = 181.5;   % iC4
    P(7)  = 189.9;   % nC4
    P(8)  = 203.0;   % iC5
    P(9)  = 209.2;   % nC5
    P(10) = 250.2;   % nC6
    
    % Plus-fractions computed from Pi = 2.51*MW(g/mol) + 15.8
    mw_g = 1000*mw;              % mw is kg/mol in your code -> convert to g/mol
    for i = 11:14                % C7+, C11+, C15+, C20+
        P(i) = 2.51*mw_g(i) + 15.8;
    end
    
    % Attach parachor to the mixture (MRST typically reads it as a field)
    Ppar = P;

    ncomp = numel(names14);
    bic   = zeros(ncomp, ncomp);

    iC1  = 1;  iN2  = 2;  iC2  = 3;  iC3  = 4;  iCO2 = 5;
    iiC4 = 6;  inC4 = 7;  iiC5 = 8;  inC5 = 9;  inC6 = 10;
    iC7p = 11; iC11p = 12; iC15p = 13; iC20p = 14;

    heavies = [iC11p iC15p iC20p];

    % --- Your BIC table (as-is) ---
    bic(iCO2, iN2) = 0.0200;
    bic(iCO2, iC1) = 0.1030;
    bic(iN2,  iC1) = 0.0310;

    bic(iCO2, iC11p) = 0.1700;
    bic(iN2,  iC11p) = 0.1400;
    bic(iC1,  iC11p) = 0.1250;

    bic(iCO2, iC15p) = bic(iCO2, iC11p);
    bic(iCO2, iC20p) = bic(iCO2, iC11p);
    bic(iN2,  iC15p) = bic(iN2,  iC11p);
    bic(iN2,  iC20p) = bic(iN2,  iC11p);
    bic(iC1,  iC15p) = bic(iC1,  iC11p);
    bic(iC1,  iC20p) = bic(iC1,  iC11p);

    bic(iC11p, iC15p) = 0.020;
    bic(iC11p, iC20p) = 0.030;
    bic(iC15p, iC20p) = 0.020;

    bic(iC2, iC3)  = 0.0031;
    bic(iC2, iC7p) = 0.0026;

    bic(iN2, iC2)  = 0.010;
    bic(iN2, iC3)  = 0.090;
    bic(iN2, iiC4) = 0.095;
    bic(iN2, inC4) = 0.095;
    bic(iN2, iiC5) = 0.100;
    bic(iN2, inC5) = 0.100;
    bic(iN2, inC6) = 0.110;

    bic(iCO2, iC2)  = 0.130;
    bic(iCO2, iC3)  = 0.125;
    bic(iCO2, iiC4) = 0.120;
    bic(iCO2, inC4) = 0.115;
    bic(iCO2, iiC5) = 0.115;
    bic(iCO2, inC5) = 0.115;
    bic(iCO2, inC6) = 0.115;

    bic(iC1, iC2)  = 0.005;
    bic(iC1, iC3)  = 0.010;
    bic(iC1, iiC4) = 0.035;
    bic(iC1, inC4) = 0.025;
    bic(iC1, iiC5) = 0.050;
    bic(iC1, inC5) = 0.030;
    bic(iC1, inC6) = 0.030;

    bic(iC2, iiC4) = 0.005;
    bic(iC2, inC4) = 0.010;
    bic(iC2, iiC5) = 0.020;
    bic(iC2, inC5) = 0.020;
    bic(iC2, inC6) = 0.020;

    bic(iC3, iiC4) = 0.000;
    bic(iC3, inC4) = 0.000;
    bic(iC3, iiC5) = 0.015;
    bic(iC3, inC5) = 0.015;
    bic(iC3, inC6) = 0.010;

    bic(iiC4, inC4) = 0.005;
    bic(iiC4, iiC5) = 0.005;
    bic(iiC4, inC5) = 0.005;
    bic(iiC4, inC6) = 0.005;

    bic(inC4, iiC5) = 0.005;
    bic(inC4, inC5) = 0.005;
    bic(inC4, inC6) = 0.005;

    bic(iiC5, inC5) = 0.000;
    bic(iiC5, inC6) = 0.000;
    bic(inC5, inC6) = 0.000;

    % Apply Dc1h to C1-heavy interactions (heavies = 12:14)
    for ih = heavies
        bic(iC1, ih) = bic(iC1, ih) + D_c1h;
    end

    bic = bic + triu(bic,1)';
    bic = 0.5*(bic + bic');

    fluid = fluid.setBinaryInteraction(bic);

    G1 = cartGrid([1 1],[1 1]); G1 = computeGeometry(G1);
    EOSModel = EquationOfStateModel(G1, fluid, 'pr');
end

%% =========================
% Pb scan and flash helpers
%% =========================
function Pb = findPb_standalone(EOSModel, T_res, z, P_init, pMin, nScan)
    pScan = logspace(log10(P_init), log10(pMin), nScan);

    k2 = [];
    for k = 1:numel(pScan)
        P = pScan(k);
        [L, x, y, ZL, ZV] = standaloneFlash(P, T_res, z, EOSModel);
        if isTrueSplit(L, x, y, ZL, ZV)
            k2 = k; break
        end
    end

    if isempty(k2), error('No true 2-phase split found down to %.2f psia.', pMin/psia); end
    if k2 == 1,     error('Already split at P_init; increase P_init.'); end

    p_hi = pScan(k2-1);
    p_lo = pScan(k2);

    tolP  = 2*psia;
    maxIt = 80;

    for it = 1:maxIt
        pm = 0.5*(p_hi + p_lo);
        [L, x, y, ZL, ZV] = standaloneFlash(pm, T_res, z, EOSModel);
        if isTrueSplit(L, x, y, ZL, ZV), p_lo = pm; else, p_hi = pm; end
        if abs(p_hi - p_lo) < tolP, break; end
    end

    Pb = p_hi;
end

function tf = isTrueSplit(L, x, y, ZL, ZV)
    V = 1 - L;
    tf = (V > 1e-6) && (max(abs(x - y)) > 1e-8) && (max(abs(ZL - ZV)) > 1e-12);
end

function K = wilsonK_row(fluid, P, T)
    Pc = fluid.Pcrit(:);
    Tc = fluid.Tcrit(:);
    w  = fluid.acentricFactors(:);
    K  = (Pc./P).*exp(5.37*(1+w).*(1 - (Tc./T)));
    K  = K(:)';
end

function [L, x, y, rhoL, rhoV, ok] = robustFlash2P_chooseMaxL(EOSModel, fluid, P, T, z)
    EOSModel = ensureVolumeShiftCapable(EOSModel);

    Lseeds  = [0.5, 0.05, 0.95, 0.2, 0.8];
    Kbase   = wilsonK_row(fluid, P, T);
    Kscales = [1, 0.5, 2, 0.2, 5];

    ok = false; bestL = -inf;
    L=nan; x=[]; y=[]; rhoL=nan; rhoV=nan;

    for ks = Kscales
        for L0 = Lseeds
            [st, conv] = seededFlashState(EOSModel, P, T, z, ks*Kbase, L0);
            if ~conv, continue; end
            if ~isfield(st,'L') || ~isfield(st,'x') || ~isfield(st,'y'), continue; end
            if ~isfield(st,'Z_L') || ~isfield(st,'Z_V'), continue; end

            Lc = st.L; xc = st.x; yc = st.y;
            if ~(Lc > 1e-10 && Lc < 1-1e-10), continue; end
            if max(abs(xc - yc)) < 1e-8, continue; end

            rhoLtmp = EOSModel.PropertyModel.computeDensity(EOSModel, P, xc, st.Z_L, T, true);
            rhoVtmp = EOSModel.PropertyModel.computeDensity(EOSModel, P, yc, st.Z_V, T, false);

            if Lc > bestL
                bestL = Lc;
                L = Lc; x = xc; y = yc;
                rhoL = rhoLtmp; rhoV = rhoVtmp;
                ok = true;
            end
        end
    end

    if ~ok
        [L2, x2, y2, ZL2, ZV2] = standaloneFlash(P, T, z, EOSModel);

        rhoL2 = EOSModel.PropertyModel.computeDensity(EOSModel, P, x2, ZL2, T, true);
        rhoV2 = EOSModel.PropertyModel.computeDensity(EOSModel, P, y2, ZV2, T, false);

        L = L2; x = x2; y = y2; rhoL = rhoL2; rhoV = rhoV2;
        ok = true;
    end
end

function [st, converged] = seededFlashState(EOSModel, P, T, z, Kinit, Linit)
    st = struct('pressure', P, 'T', T, 'components', z);
    st = EOSModel.validateState(st);

    st.K = Kinit;
    st.L = Linit;
    st.flag = 0;

    dt = 1;
    drivingForces = [];
    linsolve = [];
    nonlinsolve = struct('minIterations', 1);

    converged = false;
    for it = 1:30
        [st, ~] = EOSModel.stepFunction(st, st, dt, drivingForces, linsolve, nonlinsolve, it);
        if isfield(st,'eos') && isfield(st.eos,'converged') && all(st.eos.converged)
            converged = true;
            break
        end
    end
end