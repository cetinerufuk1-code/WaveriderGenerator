function [cone_angle,r,thetaV,Vr_grid,Vt_grid] = NewTMSolve(m1,gamma,theta_shock,dens,plots,dis)
% Taylor-Maccol (TM) solver.
% INPUTS:
% m1 -> free stream mach number
% g -> specific heat ratio 
% theta_shock -> user specified shock angle (rads)
% dens -> visualization density of streamlines
% plots -> bool, turns on/off the streamline plots
% OUTPUTS:
% cone_angle -> the half cone angle that creates the specified shock angle.


% ===== Declare TM Equation to be solved. ==========
function gdot = taylor_maccoll(t,g,gamma)
    % g(1) => radial velocity; Vr
    % g(2) => angular velocity; Vt (Vtheta)

    gdot = zeros(2,1);
    Vr = g(1);
    Vt = g(2);

    % Using TM Equation Definitions
    gdot(1)=Vt; % dVr/dtheta = Vt
    
    a=(gamma-1)/2;

    % https://sobieczky.at/aero/b31/b31-06/6-3_Known%20Flow%20fields.htm
    Numerator = a*(2*(Vr^3 - Vr) + (Vt - Vt*Vr^2 - Vt^3)*cot(t) ...
                - 2*Vr*Vt^2) - (Vr^2 * Vt^2);

    Denominator = a*(Vt^2 + Vr^2 - 1) + Vt^2;

    gdot(2) = Numerator./Denominator;
end

% =========== DECLARE Integration STOP Condition ===========
function [value,isterminal,direction] = cone_event(~,g)
    value = g(2); % Vt = 0 -> cone surface
    isterminal = 1; % stop integration
    direction = -1;
end

% Use the oblique shock relations to calculate flow properties
% behind the shock

% Deflection angle (different from cone angle)
delta=atan(2.*cot(theta_shock).*(((m1.^2).*(sin(theta_shock).^2)-1)./((m1.^2).*(gamma+cos(2*theta_shock))+2)));
% normal component of the free stream Mach No.
mn1=m1.*sin(theta_shock);
% normal component of the Mach no. after the shock
mn2=sqrt(((mn1.^2)+(2/(gamma-1)))./((2*gamma./(gamma-1)).*(mn1.^2)-1));
% calculation of Mach no. after the shock
m2=mn2./sin(theta_shock-delta);
% initial dimensionless component of velocity after shock
v_initial=(2/((gamma-1).*(m2.^2))+1).^(-.5);
% radial and normal components of the velocity calculated
% as boundary conditions
v_r_initial = v_initial.*cos(theta_shock-delta);
v_t_initial = v_initial.*sin(theta_shock-delta);

y0 = [v_r_initial,v_t_initial];

% Integration Range (shock -> inward)
theta_span = [theta_shock,1e-4];

options = odeset('Events',@(t,y) cone_event(t,y));

[theta, v, theta_event, v_event] = ode23(@(t,y) taylor_maccoll(t,y,gamma), ...
                                         theta_span, y0, options);

% When the cone_angle is determined do a more detailed pass for streamlines

theta_dense = linspace(theta_shock, theta_event, dens);

[theta_fine, v_fine] = ode45(@(t,y) taylor_maccoll(t,y,gamma), ...
                             theta_dense, y0);


% ======== Outputs =================
cone_angle = theta_event;  % radians
Vr = v_fine(:,1);
Vt = v_fine(:,2);

% fprintf("The cone angle is %.2f degs. \n",rad2deg(cone_angle))

% ======== Construct A Velocity Grid ===========
rVals = linspace(0.01,dis*2,dens);
% AFTER
thetaVals = linspace(theta_shock,cone_angle,dens);

% Plot the Cone Angle and the Shock Angle
cX = [0,dis]; cY = [0,sin(cone_angle)*dis/cos(cone_angle)];
sX = [0,dis]; sY = [0,sin(theta_shock)*dis/cos(theta_shock)];

% Matlab Magic
[r,thetaV] = meshgrid(rVals,thetaVals);
Vr_grid = repmat(Vr, 1, length(rVals));
Vt_grid = repmat(Vt, 1, length(rVals));
% ============== VISUALIZATION ==================
if plots

    x = r .* cos(thetaV);
    y = r .* sin(thetaV);
    
    Vx = Vr_grid .* cos(thetaV) +  Vt_grid .* sin(thetaV);
    Vy = Vr_grid .* sin(thetaV) - Vt_grid .* cos(thetaV);
    
    % step = 97;
    % quiver(x(1:step:end) ...
    %     ,y(1:step:end) ...
    %     ,Vx(1:step:end), ...
    %     Vy(1:step:end))
    
    
    % Cartesian grid (tighter bounds)
    [xq, yq] = meshgrid(linspace(0, dis, 150), ...
                        linspace(0, dis*tan(theta_shock), 150));
    
    % Interpolate
    Vxq = griddata(x, y, Vx, xq, yq, 'linear');
    Vyq = griddata(x, y, Vy, xq, yq, 'linear');
    
    % Mask outside cone-shock region
    theta_q = atan2(yq, xq);
    mask = (theta_q >= cone_angle) & (theta_q <= theta_shock);
    
    Vxq(~mask) = NaN;
    Vyq(~mask) = NaN;
    
    % Plot
    figure; hold on
    plot(cX,cY,"--")
    plot(sX,sY,"--")
    
    streamslice(xq, yq, Vxq, Vyq, 5)
    legend(sprintf("Cone Surface %.2f (deg)",rad2deg(cone_angle)), ...
        sprintf("Shock Surface %.2f (deg)",rad2deg(theta_shock)) )
end

end