% CE30240 Adv Principles Coursework 2025/2026
%
% Authors: Georgina Juarez Curtis, Sopna Shanmugathas
%
% 21/10/2025
% Estimated run time: 1hour 16min 14s
%
%%\
%% Variable Dictionary 
%
% General & notation
% f: feed
% p: permeate
% w: waste
% 0: initial or baseline
% sat: saturated
% crit: critical
% vals: values
% tot: total
%
% Dependent Variables - System Components
% S_i    i={-,f,f0,fh,0,sol}    [mg L^(-1)]     Substrate (COD) concentration, 
% O                             [mg L^(-1), g L^(-1)]  Dissolved oxygen
%                                                       concentration
% O_sat [=0.0017*T^2-0.2331*T+13.019]      [mg L^(-1)] Saturated DO
%                                                       concentration
% X                                      [mg L^(-1)]  Biomass concentration
%
% Operation Variables
% Q_i       i={f,p,w,...}           [L d^(-1)]            Volumetric flow rate
% J         =const.                 [L m^(-2) h^(-1)]     Membrane flux -
%                                                         Volume of filtered water produced by a unit area of membrane
% J_crit    =const.  {16-30}       [L m^(-2) h^(-1)]      Critical membrane flux - 
%                                                         Flux required to maintain a constant volume
%                                                         of wastewater in the MBR
%
% Independent Variables
% T:
% P:
% P_0: 
% t
% t_0: 
% t_F
%
% System Constants
% V_tot                                [L]          Total Volume of liquid
%                                                   wastewater in the tank*
% theta       =V/Q_f        {0.8-1.1}      [d]      Hydraulic Residence Time (HRT)
% theta_c     =V/Q_W         {15-30}       [d]      Solids Residence Time (SRT)
% A_i     i={req,}        =Q_p/J_crit      {...}      [m^2]     Membrane filtration area
% R_m                       {=7*10^11}    [m^(-1)]  Inherent membrane resistance
%
% Stoichiometic & Kinetic parameters
% 
% For growth
% mu                                                      [d^(-1)]      Biomass growth rate
% mu_max    =Y_XS/k_T               {at T=20oC, =6}       [d^(-1)]      Max specific growth rate,
%                                                                       temperature dependant
% k_T       =k_20*1.04^(T-293)   {at T=20oC, k_T=k_20}    [d^(-1)?]     Temperature adjusted growth const 
%            [T in K]
% k_d                            {at T=20oC, =0.075}      [d^(-1)]      Endogeneous biomass decay rate
% K_S                            {at T=20oC, =1750}      [mg L^(-1)]    Substrate  affinity constant based on COD
% Y_XS                           {at T=20oC, =0.55}      [mg mg^(-1)]   Stoichiometric yield coefficient based on COD
% Y_XO                           {at T=20oC, =0.7}      [mg mg^(-1)]    Stoichiometric yield coefficient based on D0
%
% For aeration
% u_g                   {0.015-0.2}   [m s^(-1)]  Gassing Rate
% k_La: [d^(-1)][=...]
%
% For P0 calc
% v    {=0.0010016}       [Pa s]  Dynamic viscosity of water at 20 
%                                 - from https://www.engineeringtoolbox.com/water-dynamic-kinematic-viscosity-d_596.html
%
% Defined parameters for interation & gen code
% i_x                   {x=1,2,3,4}    [-]    Iteration x for parameter
%                                             optimisation 
% k                                           Iteration k for tank cost
%
% Parameters for Sigmoid function
% esp_Q
% tau_Q
% D_i   i={up,dn}
%
% Units
% Volumetric: m^3 -> L changed 
% time: d, h or /s when needed
% mass: g -> mg changed
% Temperature: K
%
% Variables for costing 
% -------------------------------------------------------------


%% Initialising model -------------------------------------------------------------
clear all
clc

% Defining constants to be optimised
% Residence times
theta_vals = 0.8:0.02:1.1 ;     % [d] HRT

theta_c_vals = 15:1:30 ;        %[d] SRT

% Critical flux
J_crit_vals = 16:1:30 ;         % [L m^(-2) h^(-1)]

% Gassing rate
u_g_vals = 0.015:0.005:0.2 ;    %[m s^(-1)]

%% Iteration to determine the best possible combination of parameters -----------------------------------------------------

% Define empty vectors for the iteration results
results = [];  % store parameter combos and results
all_solutions = {};
min_residual = inf; % initialize with a large number

best_params = [];         
best_solution = struct();  

% Loop through all potential combination of parameters
for i_1 = theta_vals
    for i_2 = theta_c_vals
        for i_3 = J_crit_vals
            for i_4 = u_g_vals

            global V_tot Q_f Q_w K_S k_d k_20 Y_XS Y_XO u_g J_crit P_0 ...
            S_f0 S_fh t_s t_e D_up D_dn tau_up tau_dn t_mid_up t_mid_dn

            % Parameters being optimised through iteration
            theta = i_1;    % [d] HRT
            theta_c = i_2;  % [d] SRT
            J_crit = i_3;   % [L m^(-2) h^(-1)]
            u_g = i_4;      % [m s^(-1)]
            
            % Definition of constant parameters
            % Prelim mass balances for system constants
            % Streams
            Q_f = 150000*10^3 ;               % [L d^(-1)]
                V_tot = theta * Q_f ;              % [L] - this is total liquid wastewater working volume - not divided into tanks
            Q_w = V_tot/theta_c;                   % [L d^(-1)]
            Q_p = Q_f - Q_w;                   % [L d^(-1)]

            Q_f0 = Q_f;   % baseline flow
            eps_Q = 1e-4; % +0.01% = 0.0001
            tau_Q = 2.5;  % width

            %% Seasonal feed COD (S_f) parameters — days since 1 July
            % Units in g/L (600 mg/L = 0.6 g/L, 1800 mg/L = 1.8 g/L)
            S_f0 = 600*(10^(-3));    % [g L^(-1)] baseline COD (non-harvest)
            S_fh = 1800*(10^(-3));   % [g L^(-1)] harvest COD
            t_s = 92;        % Oct 1 since 1 July
            t_e = 214;       % Jan 31 since 1 July
           
            % Sigmoid (logistic) ramp lengths (days)
            D_up = 10;  % ramp-up duration
            D_dn = 10;  % ramp-down duration

            tau_up = D_up/4; % 2.5 days
            tau_dn = D_dn/4; % 2.5 days

            % Midpoints for the two ramps
            t_mid_up = t_s + D_up/2;  % centre of up-ramp
            t_mid_dn = t_e - D_dn/2;  % centre of down-ramp

         

            % Stoichiometric & kinetic parameters at 20oC
            mu_max = 6;                %[d^(-1)]  
            k_d = 0.075;               %[d^(-1)]
            K_S = 1750*(10^(-3));      %[g L^(-1)] ---
            Y_XS = 0.55;               %[mg mg^(-1)]
            Y_XO = 0.7;                %[mg mg^(-1)]
            
            k_20 = mu_max/Y_XS;        %[d^(-1)]

            % Aeration 
            % Transmembrane pressure
                    R_m = 7*10^11; %[m^(-1)]
                    v = 0.0010016; % [Pa s] dynamic viscosity of water at 20 
                    J_crit_s = J_crit/(10^3*(24*60^2)); % [m^3 m^(-2) s^(-1)]
                P_0 = J_crit_s*v*R_m; %[Pa]
            
            %% Resolution of ODE mass balances

            % Defining time span
                t_0 = 0;
                t_F = 365;
            t_span = [t_0, t_F];

            % Initial condition
                S_0 = S_f0;           % [g L^(-1)] - changed
                X_0 = 50*(10^(-3));   % [g L^(-1)] - changed
                O_0 = 0;              % [g L^(-1)] - changed, changes the initial conc to 0 * - change back to 2
            
            Y_0 = [S_0; X_0; O_0; P_0];

            % Solve the ODE using ode45
            options = odeset('RelTol',1e-6,'AbsTol',1e-8);
            try
                [t, y_sol] = ode15s(@ODE_component_massbalance, t_span, Y_0, options);
                    S_sol = y_sol(:,1);
                    X_sol = y_sol(:,2); 
                    O_sol = y_sol(:,3);
                    P_sol = y_sol(:,4);
            
                    residual = 0;
                    if max(S_sol) > 0.100      % Max COD 100 mg L^(-1) = 0.1 g L^(-1)
                        residual = residual + (mean(S_sol) - 0.100)^2;
                    end
                    if max(X_sol) > 20       % Max biomass 20 g/L 
                        residual = residual + (mean(X_sol) - 20)^2;
                    end
                    if min(O_sol) < 0.002     % Min DO 2 mg/L = 0.002 g L^(-2)
                        residual = residual + (0.002 - min(O_sol))^2; %%min
                    end

                    % Save results
                    results = [results; i_1, i_2, i_3, i_4, residual];
                    all_solutions{end+1} = struct('t',t,'S',S_sol,'X',X_sol,'O',O_sol,'P',P_sol);
                    
                    % Check for best result
                    if residual < min_residual
                        min_residual = residual;
                        best_params = [i_1, i_2, i_3, i_4];
                        best_solution = struct('t',t,'S',S_sol,'X',X_sol,'O',O_sol,'P',P_sol);
                    end

                catch ME
                    % If ODE fails, assign high cost
                    results = [results; i_1, i_2, i_3, i_4, 1e6];
                    fprintf('Solver failed for θ=%.2f, θc=%.2f, J=%.2f, ug=%.3f (%s)\n', ...
                        i_1, i_2, i_3, i_4, ME.message);
            end
            end
        end
    end
end

if isempty(best_params)
    error('No successful runs: check solver, parameter ranges or ODE function.');
end

%% Show best parameters
disp('Best parameter combination:');
disp(array2table(best_params, ...
    'VariableNames', {'θ','θ_c','J_crit','u_g'}));
fprintf('Minimal residual: %.6f\n', min_residual);

%% Plot best solution
t = best_solution.t; 
S_sol = (best_solution.S).*(10^3);  %[mg L^(-1)]
X_sol = best_solution.X; 
O_sol = (best_solution.O).*(10^3);  %[mg L^(-1)]
P_sol = best_solution.P;

    figure(1);
    subplot(2,2,1), plot(t,S_sol,'b')
    yline(100, '--r', 'Max COD (100mg/L)', 'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'bottom')
    xlabel('Time [days]');
    ylabel('Conc[mg L^(-1)]');
    legend('Substrate');

    subplot(2,2,2), plot(t,X_sol,'g')
    yline(20, '--r', 'Max Biomass (20 g/L)', 'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'bottom')
    xlabel('Time [days]');
    ylabel('Conc [g L^(-1)]');
    legend('Biomass');

    subplot(2,2,3), plot(t,O_sol,'r')
    yline(2, '--r', 'Min DO (2 mg/L)', 'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'bottom')
    xlabel('Time [days]');
    ylabel('Conc [mg L^(-1)]');
    legend('Dissolved Oxygen');

    subplot(2,2,4), plot(t,P_sol,'k')
    xlabel('Time [days]');
    ylabel('Pressure [Pa]');
    legend('TMP');

   %% Stream table (Feed, Permeate, Waste)

        % --- Steady-state region (exclude start-up) ---
        t_ss = t > 60;
        
        S_ss = S_sol(t_ss);    % mg/L
        X_ss = X_sol(t_ss);    % g/L
        O_ss = O_sol(t_ss);    % mg/L
        
        % Steady-state ranges
        minCOD  = min(S_ss);
        maxCOD  = max(S_ss);
        
        minX    = min(X_ss);
        maxX    = max(X_ss);
        
        minDO   = min(O_ss);
        maxDO   = max(O_ss);
        
        % Temperature (average over cycle)
        T_K = 0.0003.*(t.^2) - 0.1057.*t + 309.2;
        Temperature_C = mean(T_K(t_ss)) - 273.15;
        
        Phase = "Liquid";
        
        % ---------- Build Stream Table ----------
        StreamID   = ["1. Feed"; "3. Permeate"; "4. Waste"];
        Temperature = [Temperature_C; Temperature_C; Temperature_C];
        PhaseCol   = [Phase; Phase; Phase];
        Flow_Ld    = [Q_f; Q_p; Q_w];
        
        % Concentrations for each stream
        COD_mgL = [ ...   % COD
            S_f0, S_fh;      % Feed
            minCOD, maxCOD;      % Permeate (Sp = S)
            minCOD, maxCOD       % Waste   (well mixed) - is this right?
        ];
        
        Biomass_gL = [
            0, 0;     % Feed (X_f = 0 but you treat feed as average reactor conc? Keep reactor conc.)
            0, 0;           % Permeate (Xp = 0)
            minX, maxX      % Waste
        ];
        
        DO_mgL = [
            0, 0;   % Feed
            minDO, maxDO;   % Permeate (Op = O)
            minDO, maxDO    % Waste
        ];
        
        % Convert to table
        StreamTable = table( ...
            StreamID, ...
            Temperature, ...
            PhaseCol, ...
            Flow_Ld, ...
            COD_mgL(:,1), COD_mgL(:,2), ...
            Biomass_gL(:,1), Biomass_gL(:,2), ...
            DO_mgL(:,1), DO_mgL(:,2), ...
            'VariableNames', { ...
                'Stream', ...
                'Temperature_C', ...
                'Phase', ...
                'VolumetricFlow_Ld', ...
                'Min_COD_mgL', 'Max_COD_mgL', ...
                'Min_Biomass_gL', 'Max_Biomass_gL', ...
                'Min_DO_mgL', 'Max_DO_mgL' ...
            } ...
        );
        
        disp('STREAM TABLE');
        disp(StreamTable);

%% Cost
% Cost constants

% CAPEX
% - Lang
Lang = 4.74; % [-] lang factor

% - Module
A_module = 450; %[m^2]
L_mod = 2.19; % [m] module length
W_mod = 0.944; % [m] module plan width 
A_plan_mod = L_mod * W_mod; % [m^2] module footprint incl. allowances

% OPEX 
elec_price = 0.088; % [£/kWh]
E_other = 1.1; % [kWh per m^3] 

% Conversions
V_tot_m3 = V_tot*(10^(-3)); %[m^3]
Q_w_m3d = Q_w / 1000; % [m^3 d^(-1)]
Q_p_m3d = Q_p / 1000; % [m^3 d^(-1)]

% Span
years_operate = 7; % analysing over 10 years

   % Membrane area & modules required 
    A_tot_req = (Q_p/24)./J_crit;  % [m^2] Q_p in m^3 h^(-1), J_crit in L m^(-2) h^(-1) - this is the req=required area we need to complete our separation
                                        % *is this not total overall area?
    mods_tot_req = A_tot_req/A_module;  %[-]

    % Determining Number of Tanks

    % CAPEX for all potential number of tanks
    N_tanks_vals = (6:20)'; % All potential number of tanks

        % initializing vectors
        A_tot_ins = zeros(numel(N_tanks_vals),1);
        mods_tot_ins = zeros(numel(N_tanks_vals),1);
        mods_tank = zeros(numel(N_tanks_vals),1);
        V_tank = zeros(numel(N_tanks_vals),1);
    
    for k = 1:numel(N_tanks_vals)
        N = N_tanks_vals(k);
        A_tot_ins(k) = A_tot_req * N/(N-1); % the system must be sized such that you can run the required permeate flow with only N–1 tanks operating.
    
        mods_tot_ins(k) = ceil(A_tot_ins(k) / A_module);
        mods_tank(k) = ceil(mods_tot_ins(k) / N);
        V_tank(k) = V_tot_m3 / N;
    
    end

    % display 
    disp('Number of Tanks Optimization  Summary');
    TankSizingTable = table( ...
    N_tanks_vals, ...
    A_tot_ins, ...
    mods_tot_ins, ...
    mods_tank, ...
    V_tank, ...
    'VariableNames', { ...
        'N_tanks', ...
        'A_tot_ins', ...
        'Modules_total', ...
        'Modules_per_tank', ...
        'Tank_volume_m3' ...
    });
    disp(TankSizingTable);


    % OPEX vs CAPEX for all potential number of tanks
    for k = 1:numel(N_tanks_vals)
        N = N_tanks_vals(k);
        
        % CAPEX
                A = A_tot_ins(k); % [m^2]
            C_mem(k) = 40 * A; % [£]
    
                V = V_tank(k)
            C_tanks(k) = N * (7500 + 800 * (V^0.65)); % [£]
     
                    mods_tot = mods_tot_ins(k); %[-]
                    A_plan_tot = modules_for_now * A_plan_mod; %[m^2]
                    Q_air_tot = u_g * A_plan_tot * 3600; %[m^d d^(-1)]
                    
                    mods_online = mods_tot_ins(k) * (N-1)/N;
                    A_plan_online = mods_online * A_plan_mod;
                    Q_air_online =  u_g * A_plan_online * 3600; %[m^d d^(-1)]
    
             C_air(k) = 2900 + 38 * (Q_air_tot^0.8); % [accounting for CAPEX so tot is used] 
                    
                    Qw_Lps = Q_w_m3d * 1000 / (24*3600);
             C_waste(k) = 5300 + 159 * (Qw_Lps^0.9);

         CAPEX_inst(k) = Lang * (C_mem(k) + C_tanks(k) + C_air(k) + C_waste(k));

         % OPEX
         C_aer_day  = 2.8e-3 * Q_air_online;
         
         C_sludge = 0.20 * Q_w_m3d;
         
         C_other_e = elec_price * E_other * Q_p_m3d;

         OPEX_day(k) = C_aer_day + C_sludge + C_other_e;

         Total7y(k) = CAPEX_inst(k) + 365*years_operate * OPEX_day(k);

     end

    [~,ix_best] = min(Total7y);
    N_best = N_tanks_vals(ix_best);

        disp('N–Tank Costing Summary');
        ResultsTable = table( ...
        N_tanks_vals(:), ...             % Number of tanks
        A_tot_ins(:), ...                % Installed membrane area [m^2]
        mods_tot_ins(:), ...             % Total membrane modules installed
        mods_tank(:), ...                % Modules per tank
        V_tank(:), ...                   % Volume per tank [m^3]
        C_mem(:), ...                    % Membrane cost
        C_tanks(:), ...                  % Tank cost
        C_air(:), ...                    % Aeration CAPEX cost
        C_waste(:), ...                  % Waste pump cost
        CAPEX_inst(:), ...               % Installed CAPEX
        OPEX_day(:), ...                 % Daily OPEX
        Total7y(:), ...                 % Total 10-year cost (£)
        'VariableNames', { ...
            'N_tanks', ...
            'A_installed_m2', ...
            'Modules_total', ...
            'Modules_per_tank', ...
            'Tank_volume_m3', ...
            'C_membrane', ...
            'C_tanks', ...
            'C_air', ...
            'C_waste', ...
            'CAPEX_installed', ...
            'OPEX_per_day', ...
            'TotalCost_7yr' ...
        } ...
    );
    disp(ResultsTable);
    
    fprintf('→ Best number of tanks (minimum 7-year cost): N = %d\n', N_best);

    % Plots
    figure;
    %Total 7-year cost with best value highlighted
    subplot(3,1,1);
    plot(N_tanks_vals, Total7y/1e6, 'b-o','LineWidth',1.5); hold on;
    plot(N_best, Total7y(ix_best)/1e6, 'ro', 'MarkerSize',10, 'MarkerFaceColor','r');
    xlabel('Number of Tanks (N)');
    ylabel('10-Year Cost [£ Millions]');
    title('Total 10-Year Cost vs Number of Tanks');
    grid on;
    legend('Total Cost','Best Option','Location','best');
    
    % CAPEX component breakdown
    subplot(3,1,2);
    plot(N_tanks_vals, C_mem/1e6, '-o','LineWidth',1.2); hold on;
    plot(N_tanks_vals, C_tanks/1e6, '-o','LineWidth',1.2);
    plot(N_tanks_vals, C_air/1e6, '-o','LineWidth',1.2);
    plot(N_tanks_vals, C_waste/1e6, '-o','LineWidth',1.2);
    plot(N_tanks_vals, CAPEX_inst/1e6, 'k--','LineWidth',1.8);
    
    xlabel('Number of Tanks (N)');
    ylabel('CAPEX [£ Millions]');
    title('CAPEX Breakdown vs Number of Tanks');
    legend({'Membrane','Tanks','Aeration','Waste Pump','Total Installed CAPEX'}, ...
           'Location','best');
    grid on;
    
    % OPEX component breakdown (daily)
    subplot(3,1,3);
    plot(N_tanks_vals, C_aer_day, '-o','LineWidth',1.2); hold on;
    plot(N_tanks_vals, C_sludge * ones(size(N_tanks_vals)), '-o','LineWidth',1.2);
    plot(N_tanks_vals, C_other_e * ones(size(N_tanks_vals)), '-o','LineWidth',1.2);
    plot(N_tanks_vals, OPEX_day, 'k--','LineWidth',1.8);
    
    xlabel('Number of Tanks (N)');
    ylabel('OPEX [£ per day]');
    title('OPEX Breakdown vs Number of Tanks');
    legend({'Aeration','Sludge','Other Electricity','Total OPEX'}, ...
           'Location','best');
    grid on;


%%
%[text] ## Functions
% Mass Balance ODE 
function dydt = ODE_component_massbalance (t,y)
    global V_tot Q_f Q_w K_S k_d k_20 Y_XS Y_XO u_g J_crit P_0 ...
    S_f0 S_fh t_s t_e D_up D_dn tau_up tau_dn t_mid_up t_mid_dn
    
    S = y(1); 
    X = y(2);
    O = y(3); 
    P = y(4);
    
    % Time-varying feed COD S_f(t) (piecewise with linear ramps
    sigma = @(z) 1 ./ (1 + exp(-z));

    if t < t_s
        % Before harvest
        S_f = S_f0;
    elseif t >= t_s && t < t_s + D_up
        % Sigmoid up-ramp (10 days)
        s_up = sigma((t - t_mid_up)/tau_up);      % ~0→1 across the up window
        S_f  = S_f0 + (S_fh - S_f0)*s_up;
    elseif t >= t_s + D_up && t < t_e - D_dn
        % Full harvest plateau
        S_f = S_fh;
    elseif t >= t_e - D_dn && t <= t_e
        % Sigmoid down-ramp (last 10 days)
        s_dn = sigma((t_mid_dn - t)/tau_dn);      % ~1→0 across the down window
        S_f  = S_f0 + (S_fh - S_f0)*s_dn;
    else
        % After harvest
        S_f = S_f0;
    end

    T = 0.0003*(t^2) - 0.1057*t + 309.2;    % [K], t in days
        % Temp dependent variables
        O_sat = 0.0017*((T-273)^2) - 0.2331*(T-273) + 13.019 ; % [mg L^(-1)], T in oC
            
            k_T = k_20*(1.04^(T-293)) ;  %[?], T in K
        mu_max_T = Y_XS*k_T ;  %[d^(-1)]
    
    
    % Mass balance on components only - assuming flux does not vary 
        mu = ((mu_max_T*S)/(K_S + S)) - k_d ;      %[d^(-1)], mu_max_T in d^(-1), S in mg L^(-1), K_S in mg L^(-1)
    dSdt = (Q_f/V_tot)*(S_f - S) - (mu*X)/Y_XS;  %[g L^(-1)], Q_f in L d^(-1), V_tot in L, S_f in g L^(-1), S in g L^(-1), mu in d^(-1), X in g L^(-1), Y_XS in mg mg^(-1)
    
    dXdt = mu*X - (Q_w/V_tot)*X;  % [g L^(-1)] mu in d^(-1), X in g L^(-1), Q_w in L d^(-1), V_tot in L
    
        k_La = 1.7*(10^6)*(u_g^2.66);   %[d^(-1)], u_g in m s^(-1)
    dOdt = k_La*((O_sat.*(10^(-3))) - O) - (mu*X)/Y_XO - (Q_f*O)/V_tot;  %  [g L^(-1)] k_La in ^(-1), O_sat in g L^(-1), O in  g L^(-1), mu in d^(-1), Y_XO in mg mg^(-1), Q_f in L d^(-1), V_tot in L

    dPdt = 31.1 + 1.58*J_crit + 30.2*X- 1.74*u_g*(P - P_0); %[Pa d^(-1)], J_crit in L m^(-2) h^(-1), X in g/L, u_g n m s^(-1), P in Pa, P0 in Pa

    dydt = [dSdt; dXdt; dOdt; dPdt];
end
    


%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":16.5}
%---
