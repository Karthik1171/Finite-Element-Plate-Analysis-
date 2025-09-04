
% 3rd order polynomial deflection contour for OneSided Plate clamped 

clc; clear; close all;

a = 0.5;  
b = 0.5;  
h = 4e-3; 
q0 = 1000; 
E = 200e9; 
nu = 0.3; 
D = E * (h^3) / (12 * (1 - nu^2)); 

syms x y

% Hermite cubic basis functions in x and y

phi_x = [((x - a)^2 / a^2) * (1 + (2/a) * (x));
         ((x - a)^2 / a^2) * ((x));
         ((x)^2 / a^2) * (1 - (2/a) * (x - a));
         (1 / a^2) * ((x)^2) * (x - a)];

phi_y = [((y - b)^2 / b^2) * (1 + (2/b) * (y));
         ((y - b)^2 / b^2) * ((y));
         ((y)^2 / b^2) * (1 - (2/b) * (y - b));
         (1 / b^2) * ((y)^2) * (y - b)];

% basis functions 
phi = sym(zeros(16,1));

for i = 1:4
    for j = 1:4
        I = 4*(i-1) + j;
        phi(I) = phi_x(i) * phi_y(j);
    end
end


% second derivatives 
phi_xx = diff(phi, x, 2);
phi_yy = diff(phi, y, 2);
phi_xy = diff(diff(phi, x), y);

% stiffness matrix K
K = D * int(int( ...
    phi_xx * phi_xx.' + phi_yy * phi_yy.' + ...
    nu * (phi_xx * phi_yy.' + phi_yy * phi_xx.') + ...
    2 * (1 - nu) * phi_xy * phi_xy.', ...
    x, 0, a), y, 0, b);

% force  F
F = int(int(q0 * phi, x, 0, a), y, 0, b);

% unknown alpha values for One Edge Clamped Case
free_dofs = [3, 4, 7, 8, 11, 12, 15, 16];

%  boundary conditions 
alpha = sym('alpha', [16,1]); 
fixed_dofs = setdiff(1:16, free_dofs); 

K(fixed_dofs, :) = 0;
K(:, fixed_dofs) = 0;
K(sub2ind(size(K), fixed_dofs, fixed_dofs)) = 1; 
F(fixed_dofs) = 0; 

% unknown alpha values
alpha_values = double(K \ double(F));

% deflection function w(x,y)
w_xy = sum(alpha_values .* phi);
w_func = matlabFunction(w_xy, 'Vars', [x, y]);


[X, Y] = meshgrid(linspace(0, a, 100), linspace(0, b, 100));
W = w_func(X, Y);

% stiffness matrix K
disp('Stiffness Matrix K:');
disp(vpa(K, 4)); 

%  force  F
disp('Force F:');
disp(vpa(F, 4)); 


disp('Deflection function w(x,y):');
fprintf('\n');
disp(vpa(w_xy, 4));

% contour of deflection
figure;
contourf(X, Y, W, 30, 'LineColor', 'none');
colorbar;
xlabel('x ');
ylabel('y ');
title('Deflection w(x,y) for OneSide Clamped Plate');

% alpha values
for k = 1:16
    if ismember(k, free_dofs)
        fprintf('alpha(%d) = %.5f \n', k, alpha_values(k));
        fprintf('\n');
    else
        fprintf('alpha(%d) = 0 \n', k);
        fprintf('\n');
    end
end

fprintf(' alpha values which are zeros is due to clamped boundary condn\n')
fprintf('\n');

% basis functions phi
disp('Basis Functions phi:');
for i = 1:16
    fprintf('phi(%d) = %s\n', i, char(vpa(phi(i), 4)));
    fprintf('\n');
end

% plate thickness coordinate
syms z

% displacement  u and v
u_c_x = -z * diff(w_xy, x);
v_c_y = -z * diff(w_xy, y);

% strain 
e_c_xx = diff(u_c_x, x);
e_c_yy = diff(v_c_y, y);
e_c_xy = diff(u_c_x, y) + diff(v_c_y, x);

% stress 
sc_xx = E * (e_c_xx + nu * e_c_yy) / (1 - nu^2);
sc_yy = E * (e_c_yy + nu * e_c_xx) / (1 - nu^2);
sc_xy = 0.5 * E * e_c_xy / (1 + nu);

% von Mises stress
sc_vm = sqrt(sc_xx^2 + sc_yy^2 - sc_xx * sc_yy + 3 * sc_xy^2);

sc_vm_func = matlabFunction(sc_vm, 'Vars', [x, y, z]);

Z = h / 2; 
sigmac_vm_values = sc_vm_func(X, Y, Z);

%  von Mises stress contour
figure;
contourf(X, Y, sigmac_vm_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x ');
ylabel('y ');
title('Mises Stress Contour');

%  strain energy density function
strain_energy_density_c = 0.5 * (sc_xx * e_c_xx + sc_yy * e_c_yy + sc_xy * 0.5 * e_c_xy);

% Integrate over volume to compute total strain energy
U_c = int(int(int(strain_energy_density_c, z, -h/2, h/2), x, 0, a), y, 0, b);
U_num_c = double(U_c); % Convert to numerical value

% total strain energy
fprintf('Total strain energy in the plate: %.5f J\n', U_num_c);


% stress function 
sc_xx_func = matlabFunction(sc_xx, 'Vars', [x, y, z]);
sc_yy_func = matlabFunction(sc_yy, 'Vars', [x, y, z]);
sc_xy_func = matlabFunction(sc_xy, 'Vars', [x, y, z]);

z_vals = linspace(-h/2, h/2, 100);

x_target = 0.25;
y_target = 0.25;

sxxc_vals = sc_xx_func(x_target, y_target, z_vals);
syyc_vals = sc_yy_func(x_target, y_target, z_vals);
sxyc_vals = sc_xy_func(x_target, y_target, z_vals);

% sigma_xx vs z
figure;
subplot(2,2,1);
plot(z_vals, sxxc_vals, 'r', 'LineWidth', 1);
xlabel('z');
ylabel('\sigma_{xx}');
title('\sigma_{xx} vs. z at center');
grid on;

% sigma_yy vs z
subplot(2,2,2);
plot(z_vals, syyc_vals, 'b', 'LineWidth', 1);
xlabel('z');
ylabel('\sigma_{yy}');
title('\sigma_{yy} vs. z at center');
grid on;

%  sigma_xy vs z
subplot(2,2,3);
plot(z_vals, sxyc_vals, 'g', 'LineWidth', 1);
xlabel('z');
ylabel('\sigma_{xy}');
title('\sigma_{xy} vs. z center');
grid on;

% displacement functions 
u_c_x_func = matlabFunction(u_c_x, 'Vars', [x, y, z]);
v_c_y_func = matlabFunction(v_c_y, 'Vars', [x, y, z]);

% displacements at the mid-plane 
Z_mid = h/2;
u_c_x_values = u_c_x_func(X, Y, Z_mid);
v_c_y_values = v_c_y_func(X, Y, Z_mid);

%  u displacement contour
figure;
contourf(X, Y, u_c_x_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x ');
ylabel('y ');
title(' U Contour at Z = h/2');

%  v displacement contour
figure;
contourf(X, Y, v_c_y_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x ');
ylabel('y ');
title('V Contour at Z = h/2');

% derivatives of normal and shear stress components
d_sc_xx_dx = diff(sc_xx, x);
d_sc_xy_dy = diff(sc_xy, y);
d_sc_yy_dy = diff(sc_yy, y);
d_sc_xy_dx = diff(sc_xy, x);

% sigmazx and sigmazy 
sc_zx = -int(d_sc_xx_dx + d_sc_xy_dy, z, -h/2, z);
sc_zy = -int(d_sc_yy_dy + d_sc_xy_dx, z, -h/2, z);

d_sc_yz_dy = diff(sc_zy, y);
d_sc_xz_dx = diff(sc_zx, x);

sc_zz = -int(d_sc_yz_dy + d_sc_xz_dx, z, -h/2, z);

sc_zx_func = matlabFunction(sc_zx, 'Vars', [x, y, z]);
sc_zy_func = matlabFunction(sc_zy, 'Vars', [x, y, z]);
sc_zz_func = matlabFunction(sc_zz, 'Vars', [x, y, z]);

% stresses at (x, y) = (0.25, 0.25)
sc_zx_vals = sc_zx_func(x_target, y_target, z_vals);
sc_zy_vals = sc_zy_func(x_target, y_target, z_vals);
sc_zz_vals = sc_zz_func(x_target, y_target, z_vals);

% sigma_zx vs z
figure;
subplot(2,2,1);
plot(z_vals, sc_zx_vals, 'm', 'LineWidth', 1);
xlabel('z');
ylabel('\sigma_{zx}');
title('\sigma_{zx} vs. z at center');
grid on;

%  sigma_zy vs z
subplot(2,2,2);
plot(z_vals, sc_zy_vals, 'c', 'LineWidth', 1);
xlabel('z');
ylabel('\sigma_{zy}');
title('\sigma_{zy} vs. z at center');
grid on;

% sigma_zz vs z
subplot(2,2,3);
plot(z_vals, sc_zz_vals, 'k', 'LineWidth', 1);
xlabel('z');
ylabel('\sigma_{zz}');
title('\sigma_{zz} vs. z at center');
grid on;
