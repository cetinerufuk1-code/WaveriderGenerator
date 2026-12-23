function [x,y,z] = DoubleSweptLeadingEdgeGenerator(beta,density)
% Leading Edge Geometry Definition

% Purpose: Define the leading edge geometry of the waverider, export
% discrete coordinates x, y , z

% Constraints:
% The curve must be at least second-order differentiable.
% The local sweep angle must alway be less than 90-B where B is the shock
% angle.

% clear, clc, close all
% Default Values

if nargin < 1, beta = 10;  end 
if nargin < 2, density  = 50;  end

% ============ Aircraft Variables Decleration ================
scale = 1;
b_2 = 12 * scale; % Half Span (m)
lambda_fuselage = 77; % Sweep for fuselage (deg)
lambda_wing = 32.5 ; % Sweep for the wings (deg)
break_control = 0.22 ; % value 0 - 1
max_thickness =  1.5 * scale; % (m)
y_break = b_2 * break_control; % Spanwise position where wing takes over 
b = 2.6 ; % control blending steepness
% -
winglet_size_ctr = -0 ; % (% of max thickness 0-1)
winglet_start_ctr = 0.999 ; % (% of half span)
% -
breakS = max_thickness * 0.05;
breakB = y_break * 1.5 ;
% -
addLength = 3.5; % elongate the length of the fuselage 

% ----------- Constraints Pre-Check
% Both straight-line sweep angles must satisfy  λ < 90° − β 
sweep_limit = 90 - beta;          % [deg]
assert(lambda_fuselage <= sweep_limit, ...
    'Inner sweep %.1f° violates constraint λ < 90−β = %.1f°', ...
    lambda_fuselage, sweep_limit);
assert(lambda_wing <= sweep_limit, ...
    'Outer sweep %.1f° violates constraint λ < 90−β = %.1f°', ...
    lambda_wing, sweep_limit);


% =========== Generate the leading edge points
y = linspace(0,b_2,density);
% Define Two Distinct Sections Fuselage and Wing
x_f =  (-y * tand(lambda_fuselage)*1.2 + addLength)  * 1;
x_wing  =  -y_break * tand(lambda_fuselage) - (y-y_break) * tand(lambda_wing);

% Using Smooth Blending Function (w = 0 represents fuselage, w = 1
% represents wing)
w = 0.5* (1 + tanh( (y-y_break)/ b) ) ;
x_blend = (1-w) .* x_f + w .* x_wing;

% Mirror Symmetrically
x_left = [flip(x_blend)]; x_right = x_blend;
fitLeft = fit((-1*flip(y)'),x_left',"cubicinterp");
fitRight = fit((y)',(x_right)',"cubicinterp");
y = [-1*flip(y(2:end)),y]; 

x_left = fitLeft(y)'; x_right = fitRight(y)';

% Blend two sides together 
w = 0.5 * (1 + tanh(y/b));
x = (1-w) .* x_left + w .* x_right;
x = x + max(abs(x)); x = -x;

% ======== Sectional View Calculator (Z-Y Plane) 
wingletS = winglet_size_ctr * max_thickness;
wingletB = winglet_start_ctr * b_2;

z = [-wingletS,0,breakS,max_thickness, ...
    breakS,0,-wingletS];
y_sample = [-b_2,-wingletB,-breakB,0, ...
    breakB,wingletB,b_2];
z = interp1(y_sample,z,y,"pchip");

% ============ Verification of Leading Edge Points =================
fprintf("Verifying leading edge geometry input... \n")

problem = false;
% Constraint 1: Local Sweep angle λ < 90° − β 
tan_beta = tand(beta);

for i = 2 : length(x)-1
    dy  = y(i+1) - y(i-1);
    dz  = z(i+1) - z(i-1);
    dx  = x(i+1) - x(i-1);

    if abs(dx) < 1e-10
        % purely spanwise segment — sweep angle = 0° which always passes
        continue
    end

    ratio = sqrt(dy^2 + dz^2) / abs(dx);   % must be > tan(β)

    if ratio <= tan_beta
        fprintf(" !! Constraint 1 VIOLATED. Local sweep angle condition not satisfied. " + ...
            " Check leading edge geometry. \n");
        problem = true;
        break;
    end
end

if(~problem)
    fprintf(" Constraint 1 (local sweep angle) PASSED. \n")
end
problem = false;


% -- Constraint 2: curvature-inversion transition check ----------------------
kappa_sign = zeros(length(x)-2, 1);
for i = 2 : length(x)-1
    % signed curvature estimate from cross product of successive chords
    a1 = y(i)   - y(i-1); b1 = z(i)   - z(i-1);
    a2 = y(i+1) - y(i);   b2 = z(i+1) - z(i);
    kappa_sign(i-1) = sign(a1*b2 - a2*b1);   % same as 'e' in ICC routine
end
inversion_idx = find(diff(kappa_sign) ~= 0) + 1;

if isempty(inversion_idx)
    fprintf('  Constraint 2 (curvature-inversion): No inversions detected.\n');
else
    fprintf(' !!  Constraint 2 WARNING: Curvature inversions at indices: %s\n', ...
            num2str(inversion_idx'));
    fprintf('  !! Proceed with caution.\n');
end

% -- Constraint 3: second-order differentiability ----------------------------
% Estimate second derivatives; flag any large discontinuities
d2x = diff(diff(x));
d2z = diff(diff(z));
jump_x = max(abs(diff(d2x)));
jump_z = max(abs(diff(d2z)));
tol    = 1e-2 * max(abs(x));    % 1% of characteristic length
if jump_x < tol && jump_z < tol
    fprintf('  Constraint 3 (C² differentiability): PASSED.\n');
else
    fprintf(' !! Constraint 3 WARNING: Possible C² discontinuity detected.\n');
    fprintf('    max |Δx″| = %.4f,  max |Δz″| = %.4f  (tol = %.4f)\n', ...
            jump_x, jump_z, tol);
end

fprintf("Leading edge geometry verification. END \n")
end