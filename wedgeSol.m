function [deflection_angle] = wedgeSol(beta,M,gamma)

% Function to return the deflection angle given
% the flow properties.

num = 2 * cotd(beta) * (M^2 * (sind(beta))^2 -1);
denom = M^2 * (gamma + cosd(2*beta)) + 2;

deflection_angle = atan2(num,denom);
