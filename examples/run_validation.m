%% run_validation.m
% Example script demonstrating EOS validation against NETL Eagle Ford targets
%
% This script runs the main EOS building routine and compares results
% against the NETL benchmark targets.
%
% Requirements:
%   - MRST installed and on MATLAB path
%   - Modules: ad-core, ad-props, compositional
%
% Author: Baaba-Ya'kuub Abdul-Muumin
% Date: 2026

clear; clc;

%% Setup MRST
fprintf('=== EOS Validation Script ===\n\n');

% Check if MRST is available
try
    mrstModule add ad-core ad-props compositional
    fprintf('MRST modules loaded successfully.\n\n');
catch ME
    error(['MRST not found or modules unavailable. ', ...
           'Please ensure MRST is installed and startup.m has been run.\n', ...
           'Error: %s'], ME.message);
end

%% Define NETL benchmark targets
targets = struct();
targets.Pb_psia = 3456;        % Bubble point pressure
targets.GOR_scfSTB = 1200;     % Gas-oil ratio
targets.Bo_RBSTB = 1.64;       % Formation volume factor
targets.API = 43;              % Stock-tank oil gravity
targets.T_F = 260;             % Reservoir temperature
targets.P_psia = 6425;         % Initial reservoir pressure

fprintf('NETL Eagle Ford Benchmark Targets:\n');
fprintf('  Pb  = %.0f psia\n', targets.Pb_psia);
fprintf('  GOR = %.0f scf/STB\n', targets.GOR_scfSTB);
fprintf('  Bo  = %.2f RB/STB\n', targets.Bo_RBSTB);
fprintf('  API = %.0f°\n', targets.API);
fprintf('  T   = %.0f°F\n', targets.T_F);
fprintf('  Pi  = %.0f psia\n\n', targets.P_psia);

%% Run EOS building script
fprintf('Running EOS calibration...\n');
fprintf('----------------------------------------\n');

% Add src folder to path
addpath('../src');

% Run the main EOS building script
% (This will print locked knobs and final results)
run('../src/eos_building.m');

fprintf('----------------------------------------\n\n');

%% Compare results (if props variable is available in workspace)
if exist('props', 'var')
    fprintf('=== VALIDATION SUMMARY ===\n\n');
    
    % Calculate errors
    err_Pb = abs(props.Pb/psia - targets.Pb_psia) / targets.Pb_psia * 100;
    err_GOR = abs(props.GOR - targets.GOR_scfSTB) / targets.GOR_scfSTB * 100;
    err_Bo = abs(props.Bo - targets.Bo_RBSTB) / targets.Bo_RBSTB * 100;
    err_API = abs(props.API - targets.API) / targets.API * 100;
    
    fprintf('Property     Target    Model     Error\n');
    fprintf('--------     ------    -----     -----\n');
    fprintf('Pb (psia)    %6.0f    %6.1f    %5.2f%%\n', targets.Pb_psia, props.Pb/psia, err_Pb);
    fprintf('GOR          %6.0f    %6.1f    %5.2f%%\n', targets.GOR_scfSTB, props.GOR, err_GOR);
    fprintf('Bo           %6.2f    %6.4f    %5.2f%%\n', targets.Bo_RBSTB, props.Bo, err_Bo);
    fprintf('API          %6.0f    %6.2f    %5.2f%%\n', targets.API, props.API, err_API);
    
    fprintf('\n');
    
    % Overall assessment
    max_err = max([err_Pb, err_GOR, err_Bo, err_API]);
    if max_err < 1.0
        fprintf('✓ VALIDATION PASSED: All properties within 1%% of targets.\n');
    elseif max_err < 5.0
        fprintf('✓ VALIDATION ACCEPTABLE: All properties within 5%% of targets.\n');
    else
        fprintf('⚠ VALIDATION WARNING: Some properties exceed 5%% error.\n');
    end
else
    fprintf('Note: Run eos_building.m directly to see detailed results.\n');
end

fprintf('\n=== Validation Complete ===\n');
