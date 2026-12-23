% Trace the streamlines and construct the waverider geometry.
% 
%

% Housekeeping
clear,clc, close all
colorblue = [0, 0.4470, 0.7410];

doExport = false; % enable if you want STL file export

% ============ Design Conditions
Minf = 15;  % Freestream Mach number
beta = 11 ; % shock angle degs
gamma = 1.4;       % Specific heat ratio
dens = 50;
tol = 0.1;
[x,y,z] = DoubleSweptLeadingEdgeGenerator(beta,dens); % Edit Constants inside the file
[Bfy,Bfz,Cy,Cz,Rf] = ICCSurface(beta,x,y,z);
sParam = 0.85; % 0 extreme smoothing, 1 no smoothing

% Run Wedge Solution
wedge_angle = wedgeSol(beta,Minf,gamma);

% Assume
% B -> ICC 
% C -> Centre of Curvature
% E -> Apex of leading edge cone
% [x,y,z] -> Leading Edge (A)

% Final Waverider Geometry
Gx = []; Gy = []; Gz = [];

% =========== Lower Surface Tracer ========== 
n_streamlines = length(x);

Gx = [Gx, repmat(0,1,dens)]; Gy = [Gy, repmat(y(1),1,dens)];
Gz = [Gz, repmat(z(1),1,dens)];

zBase_prev2 = z(1) - tan(wedge_angle) * abs(x(1));
zBase_prev  = z(2) - tan(wedge_angle) * abs(x(2));
for i = 2:length(x)-1

    % Handle Wedge Case First
    if (isnan(Cz(i)))
        % Simple Deflection Surface for Wedge Case
        % Y Aligned Streamlines
        dz = tan(wedge_angle) * abs(x(i));
        xExp = linspace(x(i),0,dens); 
        zExp = linspace(z(i),z(i)-dz,dens);

        Gx = [Gx,xExp]; Gz = [Gz,zExp];
        Gy = [Gy, repmat(y(i),1,length(xExp))];
        zBase_prev2 = zBase_prev;
        zBase_prev  = zExp(end);
        continue
    end

    % Calculate the APEX Point of Leading Edge Cone
    
    dz = abs(Cz(i)) - z(i);
    dx = dz / tand(beta);
    
    Ez = z(i) + dz;
    Ex = x(i) - dx;

    % Use Taylor-Macoll to Solve the Velocity Fiel
    dis = abs(Ex);
    [cone_angle,r,thetaV,Vr_grid,Vt_grid] = NewTMSolve(Minf,gamma,deg2rad(beta),1e+03,false,dis);

    % Decleare ODE for Streamlines (in cartesian coordinates)
    r_vec = r(1,:);
    theta_vec = flip(thetaV(:,1));

    Vx_grid = Vr_grid .* cos(thetaV) + Vt_grid .* sin(thetaV);
    Vy_grid = Vr_grid .* sin(thetaV) - Vt_grid .* cos(thetaV);

    Fx = griddedInterpolant({theta_vec, r_vec}, flip(Vx_grid,1), 'linear', 'none');
    Fy = griddedInterpolant({theta_vec, r_vec}, flip(Vy_grid,1), 'linear', 'none');

    odefun = @(t,Y) [
        Fx(atan2(Y(2), Y(1)), sqrt(Y(1)^2 + Y(2)^2));   % Vx
        Fy(atan2(Y(2), Y(1)), sqrt(Y(1)^2 + Y(2)^2))    % Vy
    ];

    % Choose Seeding Point in Local Coordinates
    x0 = dx;
    y0 = dz;

    % Propogate streamline (solve streamline ODE)
    tSpan = [0 abs(Ex)/3]; % long span to ensure it crosses the baseplane
    opts = odeset('MaxStep',0.5);  % small step to stay inside domain
    [t,Y] = ode45(odefun, tSpan, [x0; y0], opts);

    % Convert streamline coordinates to the global coordinates
    xStream = Y(:,1) + Ex;
    zStream = (Y(:,2)) * -1 + Ez ;
   
    % Crop Points
    crop = xStream <= 0;
    xStream = xStream(crop);
    zStream = zStream(crop);

    if(length(xStream) <= 1)
        n_streamlines = n_streamlines - 1;
        continue
    end

    % Enforce Consistent Spacing
    xExp = linspace(xStream(1),0,dens);
    zExp = interp1(xStream,zStream,xExp,"linear","extrap");
    
    % Store
    Gx = [Gx,xExp]; Gz = [Gz,zExp];
    Gy = [Gy, repmat(y(i),1,length(xExp))];

end
Gx = [Gx, repmat(0,1,dens)]; Gy = [Gy, repmat(y(end),1,dens)];
Gz = [Gz, repmat(z(end),1,dens)];

% ========== Lower Surface Smoothing Pass ==========
% Smooth the lower surface by fitting the base-plane z-values and then
% tapering the correction from zero at the LE to full value at x = 0.

Xl = reshape(Gx, [dens, n_streamlines]);
Yl = reshape(Gy, [dens, n_streamlines]);
Zl = reshape(Gz, [dens, n_streamlines]);

% Best-fit curve through the base-plane endpoints
% Use order 2 for a simple smooth fit; change to 1 if you want linear.
[fit,~] = fit(Yl(end,:)', Zl(end,:)',"smoothingspline","SmoothingParam",sParam);
Zfit = fit(Yl(end,:));

for i = 1:n_streamlines
    dzCorr = Zfit(i) - Zl(end,i);

    if abs(Xl(1,i)) < 1e-12
        % Base-edge columns: shift the whole column
        Zl(:,i) = Zl(:,i) + dzCorr;
    else
        % Streamlines: zero shift at the leading edge, full shift at base plane
        s = (Xl(:,i) - Xl(1,i)) ./ (0 - Xl(1,i));
        s = max(0, min(1, s));
        Zl(:,i) = Zl(:,i) + dzCorr .* s;
    end
end

% Write back smoothed geometry
Gx = Xl(:).';
Gy = Yl(:).';
Gz = Zl(:).';

% Refresh the base-plane points for the base cap generator
mask = (Gx == 0);
GyB = Gy(mask);
GzB = Gz(mask);
[GyB, idx] = sort(GyB);
GzB = GzB(idx);

% ============= Upper Surface Tracer ==============
% Effectively should be a straight line
n_streamlines = n_streamlines + length(x);
Gx = [Gx, repmat(0,1,dens)]; Gy = [Gy, repmat(y(end),1,dens)];
Gz = [Gz, repmat(z(end),1,dens)];
for i = flip(2:length(x)-1)
    tempX = linspace(0,x(1,i),dens);      % from base plane to LE
    tempY = linspace(y(1,i), y(1,i),dens); % Y not constant
    tempZ = linspace(z(1,i), z(1,i),dens); % FCT Z to LE Z

    Gx = [Gx,tempX];
    Gy = [Gy,tempY];
    Gz = [Gz,tempZ];
end
Gx = [Gx, repmat(0,1,dens)]; Gy = [Gy, repmat(y(1),1,dens)];
Gz = [Gz, repmat(z(1),1,dens)];

% ============ Base Cap Generator =========
mask = (Gx == 0);
GyB = Gy(mask); GzB = Gz(mask);
% - 
[GyB, idx] = sort(GyB);
GzB = GzB(idx);
% - 
[GyB, idx] = unique(GyB);
GzB = GzB(idx);

n_streamlines = n_streamlines + length(x);
for i = 1:length(x) 
    tempX = zeros(1, dens); % X Constant
    tempY = repmat(GyB(i),1,dens); % FCT Y to lower surface Y
    tempZ = linspace(z(1,i),   GzB(i), dens); % FCT Z to lower surface Z
    Gx = [Gx, tempX];
    Gy = [Gy, tempY];
    Gz = [Gz, tempZ];
end

% Base Plane Check
figure; hold on

diffs = GzB(2:end) - GzB(1:end-1);
mask = [true, diffs <= 0.1];
GzB = GzB(mask); GyB = GyB(mask);

plot(GyB,GzB,"-",DisplayName="LowerSurface")
plot(Bfy,Bfz,"-",DisplayName="ICC")
plot(y,z,"-",DisplayName="FCT")
ylabel("Z"); xlabel("Y");
legend; axis equal
 
figure
plot(y,x,DisplayName="Leading Edge")
ylabel("X"); xlabel("Y");
set(gca, 'YDir', 'reverse')

% ========== SORTING and EXPORT ==================
X = reshape(Gx, [dens, n_streamlines]);
Y = reshape(Gy, [dens, n_streamlines]);
Z = reshape(Gz, [dens, n_streamlines]);

% Point Cloud Check
figure
plot3(Gx,Gy,Gz,"x")

figure
surf(X,Y,Z)
axis equal

if (doExport)
    surf2stl('v12.stl',X,Y,Z)
end

