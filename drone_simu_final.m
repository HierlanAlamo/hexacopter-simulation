%% Simulação de Drone - Euler Explícito (versão corrigida e coerente)
clc; clear; close all;

%% --- Parâmetros do drone ---
m = 1.5;      % massa [kg]
l = 0.25;     % distância do centro às hélices [m]
kf = 1.0e-4;  % coeficiente de empuxo
km = 2.5e-5;  % coeficiente de torque
Ir = 0.0001;  % momento de inércia do rotor
g = 9.81;     % gravidade [m/s²]
hc = 0.05;    % altura do corpo cilíndrico
Rc = 0.12;    % raio do corpo
speed = 170;
%% --- Condições iniciais ---
x = 0; y = 0; z = 0;
xp = 0; yp = 0; zp = 0;
vx = 0; vy = 0; vz = 0;
phi = 0; theta = 0; psi = 0;
phip = 0; thetap = 0; psip = 0;
p = 0; q = 0; r = 0; % velocidades angulares no corpo

dspeed = 0.001*speed;
w = [speed; speed; speed; speed; speed-dspeed; speed-dspeed]; % velocidades angulares [rad/s]
w1 = w(1); w2 = w(2); w3 = w(3); w4 = w(4); w5 = w(5); w6 = w(6);
dt = 0.01; % passo de tempo [s]
N = 1500;  % número de iterações

%% --- Pré-alocação ---
X = zeros(N,1); Y = zeros(N,1); Z = zeros(N,1);
Phi = zeros(N,1); Theta = zeros(N,1); Psi = zeros(N,1);

%% --- Loop de simulação ---
for i = 1:N
    xpp = (kf*(sin(phi)*sin(psi) + cos(phi)*cos(psi)*sin(theta))*(w1^2 + w2^2 + w3^2 + w4^2 + w5^2 + w6^2))/m;
    ypp = -(kf*(cos(psi)*sin(phi) - cos(phi)*sin(psi)*sin(theta))*(w1^2 + w2^2 + w3^2 + w4^2 + w5^2 + w6^2))/m;
    zpp = (kf*cos(phi)*cos(theta)*(w1^2 + w2^2 + w3^2 + w4^2 + w5^2 + w6^2))/m - g;
    phipp = (12*(Ir*vy*(w1 - w2 + w3 - w4 + w5 - w6) - (Rc^2*m*vy*vz)/2 + (3^(1/2)*kf*l*w2^2)/2 + (3^(1/2)*kf*l*w3^2)/2 - (3^(1/2)*kf*l*w5^2)/2 - (3^(1/2)*kf*l*w6^2)/2 + (m*vy*vz*(3*Rc^2 + hc^2))/12))/(m*(3*Rc^2 + hc^2));
    thetapp = -(12*(kf*l*w1^2 + (kf*l*w2^2)/2 - (kf*l*w3^2)/2 - kf*l*w4^2 - (kf*l*w5^2)/2 + (kf*l*w6^2)/2 + Ir*vx*(w1 - w2 + w3 - w4 + w5 - w6) - (Rc^2*m*vx*vz)/2 + (m*vx*vz*(3*Rc^2 + hc^2))/12))/(m*(3*Rc^2 + hc^2));
    psipp = -(2*km*(w1^2 - w2^2 + w3^2 - w4^2 + w5^2 - w6^2))/(Rc^2*m);
 
    %% --- CONVERSÃO PARA DERIVADAS DOS ÂNGULOS DE EULER ---
    Wn = [1 0 -sin(theta);
          0 cos(phi) cos(theta)*sin(phi);
          0 -sin(phi) cos(theta)*cos(phi)];

    % [φ̇; θ̇; ψ̇]
    ang_body = Wn*[phipp;thetapp;psipp];
    vx = ang_body(1); vy = ang_body(2); vz = ang_body(3);
    % Integra ângulos de Euler
    phip = phip + phipp * dt;
    thetap = thetap + thetapp * dt;
    psip = psip + psipp * dt;
    
    phi   = phi   + phip * dt;
    theta = theta + thetap * dt;
    psi   = psi   + psip * dt;
    
    if i == 100
        w = [speed; speed; speed; speed; speed+dspeed; speed+dspeed]; % velocidades angulares [rad/s]
        w1 = w(1); w2 = w(2); w3 = w(3); w4 = w(4); w5 = w(5); w6 = w(6);
    elseif i == 250
        w = [speed; speed; speed; speed; speed; speed]; % velocidades angulares [rad/s]
        w1 = w(1); w2 = w(2); w3 = w(3); w4 = w(4); w5 = w(5); w6 = w(6);
    elseif i == 300
        w = [speed+dspeed; speed+dspeed; speed; speed; speed; speed+dspeed]; % velocidades angulares [rad/s]
        w1 = w(1); w2 = w(2); w3 = w(3); w4 = w(4); w5 = w(5); w6 = w(6);
    elseif i == 330
        w = [speed; speed; speed; speed; speed; speed]; % velocidades angulares [rad/s]
        w1 = w(1); w2 = w(2); w3 = w(3); w4 = w(4); w5 = w(5); w6 = w(6);
    elseif i == 370
        w =  [speed-dspeed; speed-dspeed; speed; speed; speed; speed-dspeed]; % velocidades angulares [rad/s]
        w1 = w(1); w2 = w(2); w3 = w(3); w4 = w(4); w5 = w(5); w6 = w(6);
    elseif i == 400
        w = [speed; speed; speed; speed; speed; speed]; % velocidades angulares [rad/s]
        w1 = w(1); w2 = w(2); w3 = w(3); w4 = w(4); w5 = w(5); w6 = w(6);
    end


    
    %% --- ATUALIZAÇÃO TRANSLACIONAL ---
    acc = [xpp;ypp;zpp];
    vel = [xp; yp; zp] + acc * dt;
    pos = [x; y; z] + vel * dt;

    % Armazena estados
    x = pos(1); y = pos(2); z = pos(3);
    xp = vel(1); yp = vel(2); zp = vel(3);

    %% --- SALVAR DADOS ---
    X(i) = x; Y(i) = y; Z(i) = z;
    Phi(i) = phi; Theta(i) = theta; Psi(i) = psi;
end

%% --- ANIMAÇÃO ---
positions = [X Y Z];
frame_skip = 50;

fig = figure;
axis equal; hold on; grid on;
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
view(3);
r_sphere = 0.1;
[sx, sy, sz] = sphere(20);
h_sphere = surf(r_sphere*sx, r_sphere*sy, r_sphere*sz, ...
                'FaceColor','b','EdgeColor','none');
trail = plot3(0,0,0,'r','LineWidth',1.5);
title('Simulação do Movimento do Drone');

for ii = 1:frame_skip:N
    set(h_sphere, 'XData', r_sphere*sx + positions(ii,1), ...
                  'YData', r_sphere*sy + positions(ii,2), ...
                  'ZData', r_sphere*sz + positions(ii,3));
    set(trail, 'XData', positions(1:ii,1), ...
               'YData', positions(1:ii,2), ...
               'ZData', positions(1:ii,3));
    drawnow;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% --- ANIMAÇÃO ---
angles = [Phi Theta Psi];

animate_dynamic(positions, angles, l);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function animate_dynamic(positions,angles,l)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
theta_hex = (0:5)*(2*pi/6); 
prop_positions = [cos(theta_hex)'*l, sin(theta_hex)'*l, zeros(6,1)];
clf
r = 0.1*l; 
ang = linspace(0,2*pi,30);
x_circle = r*cos(ang);
y_circle = r*sin(ang);
z_circle = zeros(1,length(ang));
propeller = [x_circle', y_circle', z_circle'];

[mm, ~] = size(angles);
skip = 20;
for ii = 1:skip:mm
    x = positions(ii,1);
    y = positions(ii,2);
    z = positions(ii,3);
    phi = angles(ii,1);
    theta = angles(ii,2);
    psi = angles(ii,3);
    
    R = get_rotation(phi,theta,psi);

    %clf
    hold on

    % Desenha cada braço e hélice
    for i = 1:6
        arm_end = R * prop_positions(i,:)'; 
        arm_end = arm_end' + [x y z];

        line([x arm_end(1)], [y arm_end(2)], [z arm_end(3)], 'LineWidth',2,'Color','r');

        r_world = (R*propeller')' + arm_end;
        patch(r_world(:,1), r_world(:,2), r_world(:,3), 'r');
    end

    % ==========================
    % CÂMERA SEGUINDO O DRONE
    % ==========================
    cam_radius = 100;  % distância da câmera em relação ao drone
    cam_angle = pi/6; % ângulo de inclinação
    
    % posição da câmera atrás do drone
    camx = x - cam_radius*cos(cam_angle);
    camy = y - cam_radius*cos(cam_angle);
    camz = z + cam_radius*sin(cam_angle);
    
    campos([camx camy camz]);    % posição da câmera
    camtarget([x y z]);          % a câmera mira para o drone
    
    axis equal
    xlabel('x'); ylabel('y'); zlabel('z');
    grid on
    drawnow limitrate
end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function R = get_rotation(phi,theta,psi)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
R_x = [1    0       0; ...
       0  cos(phi) -sin(phi); ...
       0  sin(phi) cos(phi)];
   
R_y = [cos(theta)  0   sin(theta); ...
       0           1         0; ...
      -sin(theta) 0   cos(theta)]; 
   
R_z = [cos(psi) -sin(psi)  0; ...
       sin(psi)  cos(psi)  0; ...
       0           0       1];  
R = R_z*R_y*R_x;
end
