clear,clc,close all

% GUERRIERILORENZONI2017_TRANSITION Solve the flexible-price credit tightening.
%
% INPUTS:
% Set the calibration and grids in sections 1 to 3 and Anderson options in section 7.
% Run with the VFI Toolkit on the MATLAB path and a supported GPU.
%
% OUTPUTS:
% steadyStates: [2,4] table of initial and final rates, excess demand and solve times.
% transition:   [T,3] table of quarters, quarterly net rates and excess bond demand.
%               Quarter T supplies the terminal rate and has no clearing residual.
% checks:       Scalar structure with residual, bond accounting and probability mass checks.
% The figure shows the interest rate in percent, starting in the initial steady state.

%% 1. Calibration (one period is a quarter)
Params = struct();
Params.beta = 0.9774;
Params.gamma = 4;                % Relative risk aversion
Params.eta = 1.5;                % Curvature of utility from leisure
Params.psi = 15.8819;            % Weight on leisure
Params.omega = 0;                % Flexible prices
Params.v = 0.1670;               % Unemployment benefit
Params.B = 2.6712;               % Supply of government bonds
Params.Bprime = Params.B;
Params.nhours = 301;             % Equally spaced choices from zero to one
jobLoss = 0.0573;                % Quarterly probability of losing a job
jobFinding = 0.882;              % Quarterly probability of finding a job
persistence = 0.967;
innovationVariance = 0.017;
tauchenWidth = 2.1;
incomeStates = 13;               % Includes unemployment
initialLimit = 1.6005;
finalLimit = 0.8767;
tighteningQuarters = 6;
T = 150;

%% 2. Numerical settings
baseAssetPoints = 101;
interiorBondPoints = 255;
tolerance = 1e-4;                % Absolute excess demand in bond units
accountingTolerance = 1e-10;
device = gpuDevice;

vfoptions.gridinterplayer = 1;
vfoptions.ngridinterp = interiorBondPoints;
vfoptions.verbose_advice = 0;
simoptions.gridinterplayer = 1;
simoptions.ngridinterp = interiorBondPoints;
simoptions.tolerance = 1e-12;

heteroagentoptions.fminalgo = 0; % fzero for the single market-clearing rate
heteroagentoptions.toleranceGEprices = 1e-12;
heteroagentoptions.toleranceGEcondns = tolerance;
heteroagentoptions.verbose = 0;

%% 3. State space
% Include every borrowing limit so a feasible bond choice can be carried
% forward without rounding up to the nearest feasible coarse grid point.
limits = linspace(initialLimit,finalLimit,tighteningQuarters+1);
lowerBond = -1.25*initialLimit;
upperBond = 20;
assets = lowerBond+(upperBond-lowerBond)*expm1(linspace(0,1,baseAssetPoints)')/expm1(1);
a_grid = gpuArray(unique([assets; -limits(:)]));
n_a = numel(a_grid);
n_z = incomeStates;
[z_grid,pi_z] = incomeProcess(n_z,jobLoss,jobFinding,persistence,innovationVariance,tauchenWidth);

%% 4. Household problem and stationary bond market
% Hours are optimized inside the period return conditional on next-period
% bonds. The toolkit therefore has no additional discrete choice d.
n_d = 0;
d_grid = [];
DiscountFactorParamNames = {'beta'};
ReturnFn = @(aprime,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega,nhours) ...
    GuerrieriLorenzoni2017_IndirectReturn(aprime,a,z,r,gamma,psi,eta,phi,v,B,Bprime,omega,nhours);
FnsToEvaluate.A = @(aprime,a,z) a;
GeneralEqmEqns.ZeroNetAssets = @(A,B) A-B;
GEPriceParamNames = {'r'};

%% 5. Initial steady state
Params.r = 0.006;                % Starting guess for the quarterly net rate
Params.phi = initialLimit;
wait(device);
timer = tic;
priceInitial = HeteroAgentStationaryEqm_InfHorz(n_d,n_a,n_z,0,pi_z,d_grid,a_grid,z_grid, ...
    ReturnFn,FnsToEvaluate,GeneralEqmEqns,Params,DiscountFactorParamNames,[],[],[], ...
    GEPriceParamNames,heteroagentoptions,simoptions,vfoptions);
wait(device);
secondsInitial = toc(timer);

Params.r = priceInitial.r;
ParamsInitial = Params;
[VInitial,PolicyInitial] = ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z, ...
    ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
distInitial = StationaryDist_InfHorz(PolicyInitial,n_d,n_a,n_z,pi_z,simoptions);
aggInitial = EvalFnOnAgentDist_AggVars_InfHorz(distInitial,PolicyInitial,FnsToEvaluate,Params, ...
    [],n_d,n_a,n_z,d_grid,a_grid,z_grid,simoptions);
excessInitial = gather(aggInitial.A.Mean)-Params.B;

%% 6. Final steady state
Params.phi = finalLimit;
wait(device);
timer = tic;
priceFinal = HeteroAgentStationaryEqm_InfHorz(n_d,n_a,n_z,0,pi_z,d_grid,a_grid,z_grid, ...
    ReturnFn,FnsToEvaluate,GeneralEqmEqns,Params,DiscountFactorParamNames,[],[],[], ...
    GEPriceParamNames,heteroagentoptions,simoptions,vfoptions);
wait(device);
secondsFinal = toc(timer);

Params.r = priceFinal.r;
ParamsFinal = Params;
[VFinal,PolicyFinal] = ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z, ...
    ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
distFinal = StationaryDist_InfHorz(PolicyFinal,n_d,n_a,n_z,pi_z,simoptions);
aggFinal = EvalFnOnAgentDist_AggVars_InfHorz(distFinal,PolicyFinal,FnsToEvaluate,Params, ...
    [],n_d,n_a,n_z,d_grid,a_grid,z_grid,simoptions);
excessFinal = gather(aggFinal.A.Mean)-Params.B;

steadyStates = table(["Initial";"Final"],[priceInitial.r;priceFinal.r], ...
    [excessInitial;excessFinal],[secondsInitial;secondsFinal], ...
    'VariableNames',{'SteadyState','QuarterlyRate','ExcessBondDemand','Seconds'});
disp(steadyStates)
assert(all(abs(steadyStates.ExcessBondDemand)<tolerance),'A stationary bond market failed to clear.');

%% 7. Flexible-price transition
% The first tightening occurs in quarter 1. The last rate stays fixed.
ParamPath.phi = finalLimit*ones(1,T);
ParamPath.phi(1:tighteningQuarters) = limits(2:end);
PricePath0.r = linspace(priceInitial.r,priceFinal.r,T);
PathFns.Aprime = @(aprime,a,z) aprime;
PathEqns.ZeroNetAssets = @(Aprime,Bprime) Aprime-Bprime;

vfoptionspath = vfoptions;
vfoptionspath.divideandconquer = 1;
vfoptionspath.localsearch = 0;  % Type I requires local search off.
transpathoptions.GEnewprice = 2; % Anderson acceleration
transpathoptions.toleranceGEcondns = tolerance;
transpathoptions.maxiter = 500;
transpathoptions.verbose = 1;
% A positive excess demand calls for a lower interest rate.
transpathoptions.GEnewprice2.howtoupdate = {'ZeroNetAssets','r',0,0.005};
transpathoptions.anderson.type = 'I';
transpathoptions.anderson.memory = 12;
transpathoptions.anderson.alpha = 0.9;        % Weight on the fallback update
transpathoptions.anderson.restart_tau = 0.01; % Restart for nearly dependent directions
transpathoptions.anderson.safeguard_D = 50;  % Type I safeguard threshold multiplier

wait(device);
timer = tic;
[PricePath,GeneralEqmCondnPath] = TransitionPath_InfHorz(PricePath0,ParamPath,T,VFinal, ...
    distInitial,n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,PathFns,PathEqns, ...
    ParamsFinal,DiscountFactorParamNames,transpathoptions,simoptions,vfoptionspath);
wait(device);
transitionSeconds = toc(timer);

%% 8. Verify market clearing at the returned prices
vfoptionspath.localsearch = 0;
[~,PolicyPath] = ValueFnOnTransPath_InfHorz(PricePath,ParamPath,T,VFinal,PolicyFinal, ...
    ParamsFinal,n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,DiscountFactorParamNames, ...
    ReturnFn,transpathoptions,vfoptionspath);
AgentDistPath = AgentDistOnTransPath_InfHorz(distInitial,PricePath,ParamPath,PolicyPath, ...
    n_d,n_a,n_z,pi_z,T,ParamsFinal,transpathoptions,simoptions);
AggVarsPath = EvalFnOnTransPath_AggVars_InfHorz(PathFns,AgentDistPath,PolicyPath, ...
    PricePath,ParamPath,ParamsFinal,T,n_d,n_a,n_z,d_grid,a_grid,z_grid,transpathoptions,simoptions);

quarterlyRate = gather(PricePath.r(:));
bondDemand = gather(reshape(AggVarsPath.Aprime.Mean(1:T-1),[],1));
excessDemand = bondDemand-Params.Bprime;
[maximumResidual,worstQuarter] = max(abs(excessDemand));
% Average bonds chosen today should equal average holdings tomorrow.
carried = gather(reshape(sum(AgentDistPath(:,:,2:T).*a_grid,[1 2]),[],1));
checks.aggregateDifference = max(abs(excessDemand-gather(GeneralEqmCondnPath.ZeroNetAssets(:))));
checks.carryDifference = max(abs(bondDemand-carried));
checks.massError = gather(max(abs(sum(AgentDistPath,[1 2])-1),[],'all'));
transition = table((1:T)',quarterlyRate,[excessDemand;NaN], ...
    'VariableNames',{'Quarter','QuarterlyRate','ExcessBondDemand'});
fprintf('Transition solve %.2f s. Largest absolute excess demand %.10g (quarter %d, signed %+.10g).\n', ...
    transitionSeconds,maximumResidual,worstQuarter,excessDemand(worstQuarter));
fprintf('Largest difference between chosen and carried bonds %.3g.\n',checks.carryDifference);
assert(all(isfinite(quarterlyRate)) && all(abs(excessDemand)<tolerance), ...
    'The transition failed the bond-market-clearing tolerance.');
assert(checks.aggregateDifference<accountingTolerance && checks.carryDifference<accountingTolerance ...
    && checks.massError<accountingTolerance,'The independent distribution or aggregation check failed.');

figure('Name','Guerrieri and Lorenzoni (2017)');
plot(0:T,100*[priceInitial.r;quarterlyRate],'LineWidth',1.5)
xlabel('Quarter')
ylabel('Quarterly interest rate (%)')
grid on

function [z,P] = incomeProcess(n,jobLoss,jobFinding,rho,variance,width)
% INCOMEPROCESS Construct the quarterly labor productivity Markov chain.
%
% INPUTS:
% n:          Scalar number of states, including unemployment.
% jobLoss:    Scalar quarterly separation probability.
% jobFinding: Scalar quarterly job-finding probability.
% rho:        Scalar persistence of log productivity conditional on employment.
% variance:   Scalar innovation variance of log productivity.
% width:      Scalar Tauchen grid width in stationary standard deviations.
%
% OUTPUTS:
% z: [n,1] productivity grid, with unemployment first and stationary mean one.
% P: [n,n] transition matrix, with current states in rows and future states in columns.

[logZ,employed] = discretizeAR1_Tauchen(0,rho,sqrt(variance),n-1,width);
employed = employed./sum(employed,2);
hire = invariantDistribution(employed);
% New hires draw productivity from the stationary distribution of employed workers.
P = [1-jobFinding, jobFinding*hire'; jobLoss*ones(n-1,1), (1-jobLoss)*employed];
z = [0;exp(logZ)];
z = z/(z'*invariantDistribution(P));

end %end function

function mass = invariantDistribution(P)
% INVARIANTDISTRIBUTION Compute stationary probabilities for the income chain.
%
% INPUTS:
% P: [n,n] row-stochastic matrix with a unique stationary distribution.
%
% OUTPUTS:
% mass: [n,1] stationary probabilities in the same order as the rows of P.

n = size(P,1);
system = eye(n)-P';
% Replace one redundant stationarity equation with the unit-mass condition.
system(end,:) = 1;
mass = system\[zeros(n-1,1);1];

end %end function
