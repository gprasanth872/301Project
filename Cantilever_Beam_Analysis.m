% Linear Euler-Bernoulli and experimental cantilever analysis.
% Units are inches, lbf, and psi. Downward displacement is positive.
% Run this script to write comparison.csv, load_deflection.pdf, and
% hysteresis.pdf to cantilever_results beside the script.

clear; clc;

%% Geometry and material
% Confirmed physical specimen dimensions.
span_in = 4.00;                  % Free span
width_in = 1.45;                 % Specimen width
thickness_mm = 0.79;             % Specimen thickness
modulus_psi = 10.0e6;            % Assumed aluminum elastic modulus
t_in = thickness_mm / 25.4;
I_in4 = width_in * t_in^3 / 12;

%% Measurements and SOLIDWORKS results
load_lbf = [0.1344; 0.2613; 0.3881; 0.5156; 0.6419; 0.7656];

% Each column is one cycle. Transcribed from the final experimental table.
loading_in = [
    0.12500 0.12500 0.09375;
    0.18750 0.18750 0.18750;
    0.25000 0.25000 0.25000;
    0.28125 0.31250 0.28125;
    0.34375 0.34375 0.34375;
    0.45375 0.43750 0.46875];
unloading_in = [
    0.12500 0.12500 0.12500;
    0.21875 0.15625 0.21875;
    0.25000 0.28125 0.25000;
    0.31250 0.31250 0.34375;
    0.37500 0.37500 0.34375;
    0.46875 0.43750 0.46875];

% Max resultant displacement (URES) from the 0.79 mm SOLIDWORKS contours.
solidworks_ures_in = [0.0705; 0.137; 0.204; 0.271; 0.337; 0.402];

%% Closed-form solution and assembled Euler-Bernoulli beam FEM
closed_form_in = load_lbf * span_in^3 / (3 * modulus_psi * I_in4);

% Cubic Hermite beam elements with [w1 theta1 w2 theta2] per element.
% Positive theta is dw/dx under the chosen displacement convention.
nElements = 4;
ell = span_in / nElements;
nDof = 2 * (nElements + 1);
Ke = (modulus_psi * I_in4 / ell^3) * ...
    [12,      6*ell,    -12,      6*ell;
     6*ell,   4*ell^2,  -6*ell,   2*ell^2;
     -12,     -6*ell,   12,      -6*ell;
     6*ell,   2*ell^2,  -6*ell,   4*ell^2];
K = zeros(nDof);
for element = 1:nElements
    dofs = 2*element-1 : 2*element+2;
    K(dofs, dofs) = K(dofs, dofs) + Ke;
end

% Each column solves an independent force case. w and theta at the root
% stay zero, and no applied moment acts at the tip.
freeDofs = 3:nDof;
tipDof = nDof - 1;
F = zeros(nDof, numel(load_lbf));
F(tipDof, :) = load_lbf.';
q = zeros(size(F));
q(freeDofs, :) = K(freeDofs, freeDofs) \ F(freeDofs, :);
beam_fem_in = q(tipDof, :).';
assert(max(abs(beam_fem_in - closed_form_in)) < 1e-8, ...
    'The assembled beam FEM should reproduce the ideal cantilever result.');

%% Hysteresis, repeatability, and model comparisons
mean_loading_in = mean(loading_in, 2);
mean_unloading_in = mean(unloading_in, 2);
sd_loading_in = std(loading_in, 0, 2);
sd_unloading_in = std(unloading_in, 0, 2);
hysteresis_in = unloading_in - loading_in;
max_hyst_by_load_in = max(abs(hysteresis_in), [], 2);
range_loading_in = max(loading_in, [], 2) - min(loading_in, [], 2);
range_unloading_in = max(unloading_in, [], 2) - min(unloading_in, [], 2);
[maxHyst, maxHystIndex] = max(abs(hysteresis_in(:)));
[hystRow, hystCycle] = ind2sub(size(hysteresis_in), maxHystIndex);

predictions_in = [closed_form_in, beam_fem_in, solidworks_ures_in];
errors_in = bsxfun(@minus, predictions_in, mean_loading_in);
errors_pct = 100 * bsxfun(@rdivide, errors_in, mean_loading_in);
rmse_in = sqrt(mean(errors_in.^2, 1));

fprintf('\nBeam inputs: L = %.2f in, b = %.2f in, t = %.2f mm\n', ...
    span_in, width_in, thickness_mm);
fprintf('I = %.6g in^4; maximum beam FEM vs closed-form gap = %.3g in\n', ...
    I_in4, max(abs(beam_fem_in - closed_form_in)));
fprintf('Peak |unload - load| = %.5f in at %.4f lbf, cycle %d\n', ...
    maxHyst, load_lbf(hystRow), hystCycle);
fprintf('Largest across-cycle ranges: loading %.5f in, unloading %.5f in\n', ...
    max(range_loading_in), max(range_unloading_in));
fprintf('RMSE (in): closed form %.4f, beam FEM %.4f, SOLIDWORKS %.4f\n', rmse_in);
fprintf('Percent error at maximum force: closed form %.1f%%, beam FEM %.1f%%, SOLIDWORKS %.1f%%\n', ...
    errors_pct(end, :));

resultsDir = fullfile(fileparts(mfilename('fullpath')), 'cantilever_results');
if ~exist(resultsDir, 'dir')
    mkdir(resultsDir);
end
results = table(load_lbf, mean_loading_in, mean_unloading_in, ...
    sd_loading_in, sd_unloading_in, max_hyst_by_load_in, ...
    range_loading_in, range_unloading_in, closed_form_in, beam_fem_in, ...
    solidworks_ures_in, errors_pct(:,1), errors_pct(:,2), errors_pct(:,3), 'VariableNames', ...
    {'Load_lbf','MeanLoad_in','MeanUnload_in','SDLoad_in','SDUnload_in', ...
     'MaxAbsHysteresis_in','LoadRange_in','UnloadRange_in','ClosedForm_in', ...
     'BeamFEM_in','SOLIDWORKS_URES_in','ClosedFormError_pct', ...
     'BeamFEMError_pct','SOLIDWORKSError_pct'});
writetable(results, fullfile(resultsDir, 'comparison.csv'));
disp(results(:, [1, 2, 3, 9, 10, 11]));

%% Report figures
blue = [0.11 0.31 0.49];
teal = [0.08 0.47 0.43];
rose = [0.62 0.29 0.34];
slate = [0.32 0.36 0.42];
white = [1 1 1];
ink = [0.12 0.16 0.22];

figure('Color',white,'Position',[100 100 850 510]);
hold on; box on; grid on;
h(1) = plot(load_lbf, mean_loading_in, ...
    'o','Color',blue,'MarkerFaceColor',blue,'LineWidth',1.25);
unloading_red = [0.85 0 0];
h(2) = plot(load_lbf, mean_unloading_in, ...
    'o','Color',unloading_red,'MarkerFaceColor',unloading_red,'LineWidth',1.25);
h(3) = plot([0; load_lbf], [0; closed_form_in], '-', 'Color',slate,'LineWidth',1.5);
h(4) = plot(load_lbf, beam_fem_in, 'd','Color',slate, 'MarkerFaceColor','w');
h(5) = plot([0; load_lbf], [0; solidworks_ures_in], '-.','Color',teal,'LineWidth',1.5);
xlabel('Added tip load (lbf)','Color',ink);
ylabel('Tip displacement (in)','Color',ink);
legend(h, {'Measured loading','Measured unloading','Closed form','MATLAB beam FEM', ...
    'SOLIDWORKS URES'}, ...
    'Location','northwest','Color',white,'TextColor',ink,'EdgeColor',slate);
xlim([0 0.82]); ylim([0 1.10*max([loading_in(:); unloading_in(:); predictions_in(:)])]);
set(gca,'FontSize',11,'Color',white,'XColor',ink,'YColor',ink,'GridColor',slate);
exportgraphics(gca, fullfile(resultsDir,'load_deflection.pdf'), ...
    'ContentType','vector','BackgroundColor',white);

figure('Color',white,'Position',[100 100 800 420]);
hold on; grid on; box on;
yline(0, ':', 'Color',slate,'HandleVisibility','off');
plot(load_lbf, hysteresis_in(:,1), '-o','Color',blue,'LineWidth',1.25);
plot(load_lbf, hysteresis_in(:,2), '--s','Color',teal,'LineWidth',1.25);
plot(load_lbf, hysteresis_in(:,3), '-.^','Color',rose,'LineWidth',1.25);
xlabel('Added tip load (lbf)','Color',ink);
ylabel('Unloading minus loading (in)','Color',ink);
legend('Cycle 1','Cycle 2','Cycle 3','Location','northwest', ...
    'Color',white,'TextColor',ink,'EdgeColor',slate);
xlim([0.10 0.80]); ylim([-0.045 0.073]);
set(gca,'FontSize',11,'Color',white,'XColor',ink,'YColor',ink,'GridColor',slate);
exportgraphics(gca, fullfile(resultsDir,'hysteresis.pdf'), ...
    'ContentType','vector','BackgroundColor',white);
