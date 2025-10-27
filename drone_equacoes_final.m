%% CINEMÁTICA E EQUAÇÕES DE MOVIMENTO DO DRONE HEXACÓPTERO

clear; clc;
syms xpp ypp zpp phipp tethapp psipp real             % acelerações lineares e angulares
syms w1 w2 w3 w4 w5 w6 real                           % velocidades angulares dos rotores
syms Tx Ty Tz Ir real                                 % torques e inércia do rotor
syms s1 s2 s3 s4 s5 s6 real                           % sinais de sentido (caso usados)
syms kf km l m vx vy vz real                          % constantes físicas e velocidades
syms phi theta psi phip thetap psip                   % ângulos e suas derivadas
syms x y z xp yp zp hc Rc g real                      % posição, velocidades, geometria e gravidade

%% MATRIZES DE ROTAÇÃO (Corpo → Inercial)
R_x = [1    0          0;
       0  cos(phi)  -sin(phi);
       0  sin(phi)   cos(phi)];
   
R_y = [cos(theta)  0  sin(theta);
       0           1  0;
      -sin(theta)  0  cos(theta)]; 
   
R_z = [cos(psi)  -sin(psi)  0;
       sin(psi)   cos(psi)  0; 
       0          0         1]; 

R = R_z * R_y * R_x;   % Matriz de rotação total

%% VETORES ANGULARES
ang_vel = [vx; vy; vz];    % Velocidades angulares do corpo

% Soma alternada das rotações para efeito giroscópico total
rotor_sum = -w1 + w2 - w3 + w4 - w5 + w6;    

%% MATRIZ DE TRANSFORMAÇÃO ENTRE VELOCIDADES ANGULARES E TAXAS DE EULER
W = [1  sin(phi)*tan(theta)  cos(phi)*tan(theta);
     0  cos(phi)            -sin(phi);
     0  sin(phi)/cos(theta)  cos(phi)/cos(theta)];

%% MATRIZ DE TORQUES DO HEXACÓPTERO (em função das velocidades ao quadrado)
A = [0         kf*l*sin(pi/3)   kf*l*sin(2*pi/3)   0         kf*l*sin(4*pi/3)   kf*l*sin(5*pi/3);
    -kf*l     -kf*l*cos(pi/3)  -kf*l*cos(2*pi/3)  -kf*l*cos(pi)  -kf*l*cos(4*pi/3)  -kf*l*cos(5*pi/3);
    -km        km              -km                km           -km                 km];

body_torque = A * [w1^2; w2^2; w3^2; w4^2; w5^2; w6^2];  % [Tx; Ty; Tz]

%% MATRIZ DE INÉRCIA DO CORPO
I = [(1/12)*m*(3*Rc^2 + hc^2)     0                       0;
     0                            (1/12)*m*(3*Rc^2 + hc^2) 0;
     0                            0                       (1/2)*m*(Rc^2)];

%% FORÇA TOTAL GERADA PELOS ROTORES
total_thrust = kf*(w1^2 + w2^2 + w3^2 + w4^2 + w5^2 + w6^2);

%% DERIVADA DA MATRIZ W
dW = [0,  phip*cos(phi)*tan(theta) + thetap*sin(phi)*(1/cos(theta)^2),  -phip*sin(phi)*cos(theta) + thetap*cos(phi)*(1/cos(theta)^2);
      0, -phip*sin(phi),                                                -phip*cos(phi);
      0,  phip*cos(phi)*(1/cos(theta)) + phip*sin(phi)*(tan(theta)/cos(theta)),  -phip*(sin(phi)/cos(theta)) + thetap*cos(phi)*(tan(theta)/cos(theta))];

%% DINÂMICA ROTACIONAL
ang_acc = inv(I) * (-cross(ang_vel, I*ang_vel) - cross(Ir*ang_vel, [0;0;1]*rotor_sum) + body_torque);

%% TAXAS ANGULARES SEGUNDAS (EULER)
euler_acc = dW * ang_vel + inv(W) * ang_acc;

%% DINÂMICA TRANSLACIONAL
% Vetor direção da força de empuxo no referencial inercial
thrust_dir = [cos(psi)*sin(theta)*cos(phi) + sin(psi)*sin(phi);
              sin(psi)*sin(theta)*cos(phi) - cos(psi)*sin(phi);
              cos(theta)*cos(phi)];

% Aceleração linear total
acc = [0; 0; -g] + (total_thrust/m) * thrust_dir;

%% RESULTADOS FINAIS (EQUAÇÕES DE MOVIMENTO)
linear_acc = acc;             % [x¨; y¨; z¨]
angular_acc = ang_acc;        % [φ¨; θ¨; ψ¨]

EOM = simplify([linear_acc; angular_acc]);  % Vetor de EOM total

%% SAÍDA SIMBÓLICA
equations = [xpp; ypp; zpp; phipp; tethapp; psipp] == EOM;
for i=1:6
    fprintf("%s\n", equations(i));
end