% PARTE 1 - MATRIZ BEM CONDICIONADA USANDO LS %

clc; clear; format shorte;

A = [ 1.0,  0.5,  0.2, -0.1;
      0.5,  1.0, -0.3,  0.4;
     -0.2,  0.4,  1.0,  0.2;
      0.1, -0.2,  0.5,  1.0;
      0.8, -0.1,  0.4,  0.3;
     -0.3,  0.7, -0.2,  0.6;
      0.4,  0.2,  0.9, -0.5;
     -0.1, -0.5,  0.3,  0.8 ];

x_real = [1.5; -0.8; 2.0; 0.5];

% Sinal recebido na ERB com perturbação (ruído térmico)
b_ideal = A * x_real;
% Na pratica o ruido é aleatório, mas para fins de reprodutibilidade utilizamos uma matriz fixa
ruido =  [0.05; -0.03; 0.02; 0.04; -0.01; 0.05; -0.02; 0.01];
b = b_ideal + ruido;

% Tentativa de Inversa Direta
try
    % vai dar erro pois A não é quadrada
    x_inv = inv(A) * b;
catch ME
    fprintf('Erro: %s\n\n', ME.message);
end

% Solução via Equações Normais (LS)
AtA = A' * A;
x_ls = (AtA) \ (A' * b);

% e_LS
erro_estimacao = norm(x_real - x_ls) / norm(x_real);

% residuo
res_estimacao = norm(b - A*x_ls);

fprintf('Condicionamento de A: %.2e\n', cond(A));
fprintf('Condicionamento de A''*A: %.2e\n', cond(AtA));
fprintf('Erro relativo da estimação (LS): %.4e\n\n', erro_estimacao);
fprintf('Residuo de Ax (LS): %.4e\n\n', res_estimacao);

% Mostrando que x_ls é similar a x_real
disp(table(x_real,x_ls,...
    'VariableNames',{'x_real','x_estimado'}))