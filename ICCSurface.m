function [Bfy,Bfz,Cy,Cz,Rf] = ICCSurface(Beta,x,y,z)
% Purpose : Solving for ICC surface using leading edge cones.
% Theory covered in Li et al. Leading-Edge Cone Method for Waverider Design
%
% clear, clc, close all

% ============= Define Constants & Variables
Rf = zeros(length(x),1); % ICC Radius 
Bfy = zeros(length(x),1); % ICC Points (y)
Bfz = zeros(length(x),1); % ICC Points (z)
Cy = zeros(length(x),1); % ICC Curvature Centre Points (y)
Cz = zeros(length(x),1); % ICC Curvature Centre Points (z)

% Calculate Radius of Leading Edge Cone
r = -1 .* x * tand(Beta);

% Loop over the entire range
for i = 2:length(x)-1

    a1 = y(i) - y(i-1); a2 = y(i+1) - y(i);
    b1 = z(i) - z(i-1); b2 = z(i+1) - z(i);
    c1 = r(i) - r(i-1); c2 = r(i+1) - r(i);
    d1 = (y(i)^2+z(i)^2-r(i)^2-y(i-1)^2-z(i-1)^2+r(i-1)^2)/2;
    d2 = (y(i+1)^2+z(i+1)^2-r(i+1)^2-y(i)^2-z(i)^2+r(i)^2)/2;
    e = a1*b2 - a2*b1; % n
    f1 = b1*c2-b2*c1;  % n 
    f2 = a1*c2 - a2*c1; % s
    g1 = b1*d2 - b2*d1; % s 
    g2 = a1*d2 - a2*d1; % n

    J = f1^2 + f2^2 - e^2;
    K = 2* (f1*g1 + f2*g2 + y(i)*f1*e - z(i)*f2*e + e^2*r(i));
    L = (g2 - e*z(i))^2 + (g1 + e*y(i))^2 - e^2*r(i)^2;

    if ~((K^2 - 4*J*L) < 0) % Exit if result is imaginary
        R(1,1) = ( -K + sqrt(K^2 - 4*J*L)  ) / (2*J);
        R(1,2) = ( -K - sqrt(K^2 - 4*J*L)  ) / (2*J);
    else
        disp("ICC generation fatal error.")
        continue
    end

    if J < 1e-12               % Handle J ~ 0 (Wedge Case)

        thet = atan2(b1,a1);
        phi = asin(c1/(sqrt(a1^2+b1^2)));
        alpha = thet - phi;
        
        n = [-sin(alpha) , cos(alpha)];

        YB1 = y(i) + r(i) * n(1); YB2 = y(i) - r(i) * n(1);
        ZB1 = z(i) + r(i) * n(2); ZB2 = z(i) - r(i) * n(2);
        
        if (ZB1 < z(i))
            Bfy(i,1) = YB1; Bfz(i,1) = ZB1;
        elseif (ZB2 < z(i))
            Bfy(i,1) = YB2; Bfz(i,1) = ZB2; 
        end

        Rf(i) = NaN;
        Cy(i) = NaN; Cz(i) = NaN;

        continue
    end 

    % ======= !!! VERIFICATION OF THESE EQUATIONS NEEDED !!! ========
    Y1 = -(f1*R(1,1) + g1) * (1/e); Y2 = -(f1*R(1,2) + g1) * (1/e);
    Z1 = (f2*R(1,1) + g2) * (1/e);  Z2 = (f2*R(1,2) + g2) * (1/e);

    % Calculate the ICC Point Bi for two different values

    YB1 = Y1 + (R(1,1)/(R(1,1)-r(i))) * (y(i)-Y1);
    ZB1 = Z1 + (R(1,1)/(R(1,1)-r(i))) * (z(i)-Z1);

    YB2 = Y2 + (R(1,2)/(R(1,2)-r(i))) * (y(i)-Y2);
    ZB2 = Z2 + (R(1,2)/(R(1,2)-r(i))) * (z(i)-Z2);

    % Ensure ICC Point is below FCC and pass on the final value

    if (ZB1 < z(i))
        Bfy(i,1) = YB1; Bfz(i,1) = ZB1; Rf(i,1) = R(1,1);
        Cy(i,1) = Y1; Cz(i,1) = Z1;

        % if (sign(Cz(i,1)) == -1)
        %     fprintf("!! Warn Cz < 0. \n")
        % end

    elseif (ZB2 < z(i))
        Bfy(i,1) = YB2; Bfz(i,1) = ZB2; Rf(i,1) = R(1,2);
        Cy(i,1) = Y2; Cz(i,1) = Z2;

        % if (sign(Cz(i,1)) == -1)
        %     fprintf("!! Warn Cz < 0. \n")
        % end

    else
        fprintf("No valid ICC solutions. FCTZ %.2f, ZB1 %.2f ZB2 %.2f \n", ...
            z(i), ZB1, ZB2);
    end
end

% Interpolate result to smooth ICC Out

mask = ~(Bfz == 0);
Bfz = Bfz(mask); Bfy = Bfy(mask);

% 
[BfyUn, idx] = unique(Bfy, "stable");
BfzUn = Bfz(idx);

[BfyUn, sortIdx] = sort(BfyUn);
BfzUn = BfzUn(sortIdx);


Bfz = interp1(BfyUn, BfzUn, sort(y), "linear");
Bfy = y; 

end

