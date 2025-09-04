% 3rd order polynomial deflection contour for simply supported case
clc; clear; close all;
a = 0.5;  
b = 0.5;  
h = 4e-3; 
q0 = 1000; 
E = 200e9; 
nu = 0.3; 
D = E * (h^3) / (12 * (1 - nu^2)); 

syms x y

% Hermite cubic basis functions in x and y directions
phi_x = [(x - a)^2 * (1 + 2*(x)/a) / a^2;
         (x - a)^2 * (x) / a^2;
         (x)^2 * (1 - 2*(x - a)/a) / a^2;
         (x)^2 * (x - a) / a^2];

phi_y = [(y - b)^2 * (1 + 2*(y)/b) / b^2;
         (y - b)^2 * (y) / b^2;
         (y)^2 * (1 - 2*(y - b)/b) / b^2;
         (y)^2 * (y - b) / b^2];

% Construct basis functions phi_I(x,y)
phi = cell(16,1);
for i = 1:4
    for j = 1:4
        I = 4*(i - 1) + j;
        phi{I} = phi_x(i) * phi_y(j);
    end
end

% second derivatives
phi_xx = cellfun(@(f) diff(f, x, 2), phi, 'UniformOutput', false);
phi_yy = cellfun(@(f) diff(f, y, 2), phi, 'UniformOutput', false);
phi_xy = cellfun(@(f) diff(diff(f, x), y), phi, 'UniformOutput', false);

% stiffness matrix K_ij
K = sym(zeros(16,16));
for i = 1:16
    for j = 1:16
        integrand = D * (phi_xx{j} * phi_xx{i} + phi_yy{j} * phi_yy{i} + ...
                        nu * (phi_xx{j} * phi_yy{i} + phi_yy{j} * phi_xx{i}) + ...
                        2*(1-nu) * phi_xy{j} * phi_xy{i});
        K(i,j) = int(int(integrand, x, 0, a), y, 0, b); 
    end
end

% force vector F_i
F = sym(zeros(16,1));
for i = 1:16
    F(i) = int(int(q0 * phi{i}, x, 0, a), y, 0, b);
end

% nonzero alpha values for Simply Supported Case
nonzero_alphas = [6, 8, 14, 16]; 

% K and F according to boundary conditions
for k = 1:16
    if ~ismember(k, nonzero_alphas)  
        K(:, k) = 0;
        K(k, :) = 0;
        K(k, k) = 1;
        F(k) = 0;
    end
end

K_num = double(K);
F_num = double(F);

% for unknown alpha values
sol_num = K_num \ F_num;

disp(['Rank of Stiffness Matrix K: ', num2str(rank(K_num))]);
disp('Stiffness Matrix K:');
disp(vpa(K_num,4));

disp('Force F:');
disp(vpa(F_num,4));

disp('Alpha values:');
fprintf('\n');
for k = 1:16
    if ismember(k, nonzero_alphas)
        fprintf('alpha(%d) = %.5f \n', k, sol_num(k));
        fprintf('\n');
    else
        fprintf('alpha(%d) = 0 \n', k);
        fprintf('\n');
    end
end

fprintf(' alpha values which are zeros is due to Simply supported boundary condn\n ')
fprintf('\n');

% basis functions phi
disp('Basis Functions phi:');
fprintf('\n');
for i = 1:16
    fprintf('phi(%d) = %s\n', i, char(vpa(phi(i), 4)));
    fprintf('\n');
end

% deflection function w(x,y)
w_xy = sum(sol_num' .* [phi{:}]);

w_func = matlabFunction(w_xy, 'Vars', [x, y]);

[X, Y] = meshgrid(linspace(0, a, 100), linspace(0, b, 100));
W = w_func(X, Y);

% contour of w(x,y)
figure;
contourf(X, Y, W, 20, 'LineColor', 'none');
colorbar;
xlabel('x ');
ylabel('y ');
title('Deflection w(x,y)');


syms z
% displacements u and v
u_x = -z * diff(w_xy, x);
v_y = -z * diff(w_xy, y);

% strain 
exx = diff(u_x, x);
eyy = diff(v_y, y);
exy = diff(u_x, y) + diff(v_y, x);

% stress 
sxx = E * (exx + nu * eyy) / (1 - nu^2);
syy = E * (eyy + nu * exx) / (1 - nu^2);
sxy = 0.5 * E * exy / (1 + nu);

% von Mises stress
s_vm = sqrt(sxx^2 + syy^2 - sxx * syy + 3 * sxy^2);

s_vm_func = matlabFunction(s_vm, 'Vars', [x, y, z]);

Z = h / 2; 
s_vm_values = s_vm_func(X, Y, Z);

% Plot von Mises stress contour
figure;
contourf(X, Y, s_vm_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x ');
ylabel('y ');
title('Mises Stress Contour');

% strain energy density function
strain_energy_density = 0.5 * (sxx * exx + syy * eyy + sxy * 0.5 * exy);

U = int(int(int(strain_energy_density, z, -h/2, h/2), x, 0, a), y, 0, b);
U_num = double(U); 


fprintf('Total strain energy in the plate: %.5f J\n', U_num);

sxx_func = matlabFunction(sxx, 'Vars', [x, y, z]);
syy_func = matlabFunction(syy, 'Vars', [x, y, z]);
sxy_func = matlabFunction(sxy, 'Vars', [x, y, z]);

z_vals = linspace(-h/2, h/2, 100);

% stress at (x, y) = (0.25, 0.25)
x_target = 0.25;
y_target = 0.25;

sxx_vals = sxx_func(x_target, y_target, z_vals);
syy_vals = syy_func(x_target, y_target, z_vals);
sxy_vals = sxy_func(x_target, y_target, z_vals);

% sigma_xx vs z
figure;
subplot(2,2,1);
plot(z_vals, sxx_vals, 'r', 'LineWidth', 1);
xlabel('z');
ylabel('\sigma_{xx}');
title('\sigma_{xx} vs. z at center');
grid on;

% sigma_yy vs z
subplot(2,2,2);
plot(z_vals, syy_vals, 'b', 'LineWidth', 1);
xlabel('z');
ylabel('\sigma_{yy}');
title('\sigma_{yy} vs. z at center');
grid on;

% sigma_xy vs z
subplot(2,2,3);
plot(z_vals, sxy_vals, 'g', 'LineWidth', 1);
xlabel('z');
ylabel('\sigma_{xy}');
title('\sigma_{xy} vs. z at center');
grid on;

% displacement functions 
u_x_func = matlabFunction(u_x, 'Vars', [x, y, z]);
v_y_func = matlabFunction(v_y, 'Vars', [x, y, z]);

% displacements at the mid-plane (z = 0)
Z_mid = h/2;
u_x_val = u_x_func(X, Y, Z_mid);
v_y_val = v_y_func(X, Y, Z_mid);

%  u displacement contour
figure;
contourf(X, Y, u_x_val, 20, 'LineColor', 'none');
colorbar;
xlabel('x ');
ylabel('y ');
title(' U Contour at Z = h/2');

% v displacement contour
figure;
contourf(X, Y, v_y_val, 20, 'LineColor', 'none');
colorbar;
xlabel('x ');
ylabel('y ');
title(' V Contour at Z = h/2');

% derivatives of normal and shear stress 
d_sxx_dx = diff(sxx, x);
d_sxy_dy = diff(sxy, y);
d_syy_dy = diff(syy, y);
d_sxy_dx = diff(sxy, x);

%  sigmazx and sigmazy 
szx = -int(d_sxx_dx + d_sxy_dy, z, -h/2, z);
szy = -int(d_syy_dy + d_sxy_dx, z, -h/2, z);

% Compute the derivative terms for sigmazz
d_sigmayz_dy = diff(szy, y);
d_sigmaxz_dx = diff(szx, x);

sigmazz = -int(d_sigmayz_dy + d_sigmaxz_dx, z, -h/2, z);

szx_func = matlabFunction(szx, 'Vars', [x, y, z]);
szy_func = matlabFunction(szy, 'Vars', [x, y, z]);
szz_func = matlabFunction(sigmazz, 'Vars', [x, y, z]);

% Evaluate stresses at (x, y) = (0.25, 0.25)
szx_vals = szx_func(x_target, y_target, z_vals);
szy_vals = szy_func(x_target, y_target, z_vals);
szz_vals = szz_func(x_target, y_target, z_vals);

% sigma_zx vs z
figure;
subplot(2,2,1);
plot(z_vals, szx_vals, 'm', 'LineWidth', 1);
xlabel('z');
ylabel('\sigma_{zx}');
title('\sigma_{zx} vs. z at center');
grid on;

%  sigma_zy vs z
subplot(2,2,2);
plot(z_vals, szy_vals, 'c', 'LineWidth', 1);
xlabel('z');
ylabel('\sigma_{zy} ');
title('\sigma_{zy} vs. z at (x, y) = (0.25, 0.25)');
grid on;

% sigma_zz vs z
subplot(2,2,3);
plot(z_vals, szz_vals, 'k', 'LineWidth', 1);
xlabel('z');
ylabel('\sigma_{zz}');
title('\sigma_{zz} vs. z at center');
grid on;
