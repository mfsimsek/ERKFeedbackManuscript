%% Parameter search:
% pERK feedback directly inhibits pMEK.
% pRSK feedback inhibits upstream activator A.
%
% State variables:
% y(1) = A     upstream activator
% y(2) = M     pMEK
% y(3) = P     pERK
% y(4) = R     pRSK

clear;
close all;
clc;

%% Fixed model parameters

par.kA   = 0.20; % A activation
par.dA   = 0.02; % A degradation/clearance

par.kM   = 1.00; % M activation
par.dM   = 0.20; % M degradation/clearance

par.kP   = 0.50; % P activation
par.dP   = 0.50; % P degradation/clearance
par.Etot = 10.0; % Total E concentration

par.kR   = 0.20; % R activation
par.dR   = 0.10; % R degradation/clearance
par.Rtot = 10.0; % Total R concentration

% Hill constants and coefficients
par.KP = 4.0; % EC50 for P feedback
par.KR = 5.0; % EC50 for R feedback

par.nP = 2.0; % hill coefficient for P feedback
par.nR = 2.0; % hill coefficient for R feedback 

% Numerical parameters
par.dt = 0.02; % simulation time steps
par.T  = 1200.0; % total simulation duration

% Use a nonzero perturbation so that stability is tested dynamically
par.perturbation = 0.02; 

%% Feedback conditions

% Baseline: both feedbacks intact
conditions(1).name = 'Baseline'; % no drug control
conditions(1).feedbackP = 1.0;
conditions(1).feedbackR = 1.0;

% pERK inhibited
conditions(2).name = 'pERK inhibited';
conditions(2).feedbackP = 0.04; % ERK inhibitor strength^-1
conditions(2).feedbackR = 1.0;

% pRSK inhibited
conditions(3).name = 'pRSK inhibited';
conditions(3).feedbackP = 1.0;
conditions(3).feedbackR = 0.04; % RSK inhibitor strength^-1

%% Initial state
%
% [A, pMEK, pERK, pRSK]

initialState = [0.5, 0.5, 2.0, 3.0];

%% Parameter-space search

% Parameter ranges to search
uValues = [0.25 0.5 1.0 2.0 4.0 8.0 16.0]; % upstream signal

betaPRatio = [0.125 0.25 0.5 1.0 2.0 4.0 8.0]; % betaP/betaR for feedback of P

betaRValues = [2.0 4.0 8.0 16.0 32.0 64.0 128.0]; % betaR for feedback of R

tauPValues = [2.0 3.0 5.0 8.0 13.0 21.0]; % time delay for P feedback

tauRValues = [10.0 15.0 20.0 25.0 35.0 50.0]; % time delay for R feedback

% Amplitude criteria
%
% Baseline must have small late-time amplitudes.
% Inhibited cases must have sufficiently large late-time amplitudes.
%
% The amplitudes are measured for [pMEK, pERK, pRSK].

baselineThreshold = 1e-3;
oscillationThreshold = 0.05;

% Require at least 1 of the three pathway variables to oscillate.
minimumOscillatingVariables = 1;

foundCandidate = false;
candidateNumber = 0;

fprintf('Starting parameter search...\n\n');

for iu = 1:length(uValues)

    par.u = uValues(iu);

    for ibP = 1:length(betaPRatio)        

        for ibR = 1:length(betaRValues)

            par.betaR = betaRValues(ibR);
            par.betaP = betaRValues(ibR) * betaPRatio(ibP);

            for itP = 1:length(tauPValues)

                par.tauP = tauPValues(itP);

                for itR = 1:length(tauRValues)

                    par.tauR = tauRValues(itR);

                    % Simulate baseline
                    [t0, y0] = simulateModel( ...
                        par, conditions(1), initialState);

                    % Simulate pERK-inhibition
                    [t1, y1] = simulateModel( ...
                        par, conditions(2), initialState);

                    % Simulate pRSK-inhibition
                    [t2, y2] = simulateModel( ...
                        par, conditions(3), initialState);

                    % Calculate late-time amplitudes.
                    % Columns 2:4 are pMEK, pERK, pRSK.
                    amp0 = lateAmplitude(t0, y0);
                    amp1 = lateAmplitude(t1, y1);
                    amp2 = lateAmplitude(t2, y2);

                    % Baseline stability criterion
                    baselineStable = all(amp0 < baselineThreshold);

                    % Count oscillating variables in each inhibited case
                    nOscillating_ERK = sum(amp1 > oscillationThreshold);
                    nOscillating_RSK = sum(amp2 > oscillationThreshold);

                    ERKInhibitionOscillates = ...
                        nOscillating_ERK >= minimumOscillatingVariables;

                    RSKInhibitionOscillates = ...
                        nOscillating_RSK >= minimumOscillatingVariables;

                    % Requested behavior
                    if baselineStable && ...
                       ERKInhibitionOscillates && ...
                       RSKInhibitionOscillates

                        candidateNumber = candidateNumber + 1;
                        foundCandidate = true;

                        fprintf('\nCandidate %d found\n', candidateNumber);
                        fprintf('------------------------------------------\n');
                        fprintf('u     = %.6g\n', par.u);
                        fprintf('betaP = %.6g\n', par.betaP);
                        fprintf('betaR = %.6g\n', par.betaR);
                        fprintf('tauP  = %.6g\n', par.tauP);
                        fprintf('tauR  = %.6g\n', par.tauR);

                        fprintf('\nLate-time amplitudes [pMEK pERK pRSK]\n');

                        fprintf('Baseline:\n');
                        fprintf('  ');
                        fprintf('%.6g ', amp0);
                        fprintf('\n');

                        fprintf('pERK feedback inhibited:\n');
                        fprintf('  ');
                        fprintf('%.6g ', amp1);
                        fprintf('\n');

                        fprintf('pRSK feedback inhibited:\n');
                        fprintf('  ');
                        fprintf('%.6g ', amp2);
                        fprintf('\n');

                        % Plot this candidate
                        plotCandidate( ...
                            t0, y0, t1, y1, t2, y2, par);

                        %return;
                    end
                end
            end
        end
    end
end

if ~foundCandidate
    fprintf('\nNo candidate was found in the searched parameter space.\n');
    fprintf('Try expanding the parameter ranges or relaxing the criteria.\n');
end


%% ========================================================================
function [time, trajectory] = simulateModel(par, condition, initialState) 
% Simulate the delayed differential equations model using the forward Euler method.

dt = par.dt;
T  = par.T;

nSteps = round(T/dt) + 1;
time = (0:nSteps-1)'*dt;

% Convert delays to integer time-step indices
delayP = round(par.tauP/dt);
delayR = round(par.tauR/dt);

maxDelay = max(delayP, delayR);

% State matrix:
% Column 1: A
% Column 2: pMEK
% Column 3: pERK
% Column 4: pRSK

Y = zeros(nSteps + maxDelay, 4);

% Perturbed constant history
history = initialState .* [1 + par.perturbation, 1 - par.perturbation, 1 + par.perturbation, 1 - par.perturbation];

for i = 1:maxDelay
    Y(i,:) = history;
end

% Method-of-steps integration
for i = maxDelay+1 : nSteps+maxDelay-1

    % Current states
    A = Y(i,1);
    M = Y(i,2);
    P = Y(i,3);
    R = Y(i,4);

    % Delayed states
    Pdel = Y(i-delayP,3);
    Rdel = Y(i-delayR,4);

    % pERK feedback directly onto pMEK activation
    ERKFeedback = condition.feedbackP * par.betaP * (Pdel/par.KP)^par.nP;

    % pRSK feedback onto upstream activator A
    RSKFeedback = condition.feedbackR * par.betaR * (Rdel/par.KR)^par.nR;

    % Differential equations

    % pRSK inhibits upstream activator A
    dAdt = par.kA*(par.u - A) - par.dA*A - RSKFeedback*A;

    % pERK inhibits pMEK activation directly
    dMdt = par.kM*A/(1 + ERKFeedback) - par.dM*M;

    % pMEK activates pERK
    dPdt = par.kP*M*(par.Etot - P) - par.dP*P;

    % pERK activates pRSK
    dRdt = par.kR*condition.feedbackP*P*(par.Rtot - R) - par.dR*R;

    % Forward Euler step
    Y(i+1,1) = A + dt*dAdt;
    Y(i+1,2) = M + dt*dMdt;
    Y(i+1,3) = P + dt*dPdt;
    Y(i+1,4) = R + dt*dRdt;

    % Prevent negative concentrations
    Y(i+1,:) = max(Y(i+1,:), 0);
end

% Remove artificial history points
trajectory = Y(maxDelay+1 : maxDelay+nSteps, :);

end


%% ========================================================================
function amplitudes = lateAmplitude(time, trajectory) 
% Calculate late-time peak-to-peak amplitudes.
%
% Returns amplitudes for:
% [pMEK, pERK, pRSK]

lateFraction = 0.20; % check out dynamics for the last 20% of simulation time

firstIndex = floor((1-lateFraction)*length(time)) + 1;

lateData = trajectory(firstIndex:end, 2:4);

amplitudes = max(lateData,[],1) - min(lateData,[],1); % measure amplitudes using min to max

end


%% ========================================================================
function plotCandidate(t0, y0, t1, y1, t2, y2, par) 
% Plot the candidate parameter set.

plotWindow = 400; %plot last 400 minutes of simulation time
plotStart = par.T - plotWindow;

figure('Color','w','Position',[100 100 1100 900]);

variableNames = {'Upstream activator A', ...
                 'pMEK', ...
                 'pERK', ...
                 'pRSK'};

for variable = 1:4

    subplot(4,1,variable);
    hold on;

    keep0 = t0 >= plotStart;
    keep1 = t1 >= plotStart;
    keep2 = t2 >= plotStart;

    plot(t0(keep0), y0(keep0,variable), 'k', 'LineWidth', 1.2);

    plot(t1(keep1), y1(keep1,variable), 'r', 'LineWidth', 1.2);

    plot(t2(keep2), y2(keep2,variable), 'b', 'LineWidth', 1.2);

    ylabel(variableNames{variable});
    grid on;
    xlim([plotStart par.T]);

    if variable == 1
        title('Candidate delayed-feedback dynamics');
        legend('Baseline', ...
               'pERK feedback inhibited', ...
               'pRSK feedback inhibited', ...
               'Location','best');
    end

    if variable == 4
        xlabel('Time');
    end

    hold off;
end

end