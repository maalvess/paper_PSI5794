% PARTE 2 - MATRIZ MAL-CONDICIONADA + PRECISAO %

A = [ 1.0,  0.5,  0.2, -0.1;
    0.5,  1.0, -0.3,  0.4;
    -0.2,  0.4,  1.0,  0.2;
    0.1, -0.2,  0.5,  1.0;
    0.8, -0.1,  0.4,  0.3;
    -0.3,  0.7, -0.2,  0.6;
    0.4,  0.2,  0.9, -0.5;
    -0.1, -0.5,  0.3,  0.8 ];

A_ill = A;
A_ill(:,4) = A(:,1) + 1e-5 * A(:,4);
         
x_real = [1.5; -0.8; 2.0; 0.5];

ruido = 1e-4 * [0.05; -0.03; 0.02; 0.04; -0.01; 0.05; -0.02; 0.01];
b = (A_ill * x_real) + ruido;

% Variáveis em Single
A_single = single(A_ill);
b_single = single(b);

% --- SOLUÇÕES ---

% Eq. Normais (Double e Single)
x_norm_double = (A_ill'*A_ill) \ (A_ill'*b);
erro_norm_double = (norm(x_real - x_norm_double) / norm(x_real));
res_double = norm(b - A_ill*x_norm_double);

x_norm_single = (A_single'*A_single) \ (A_single'*b_single);
erro_norm_single = (norm(x_real - double(x_norm_single)) / norm(x_real));
res_single = norm(b - A_ill*double(x_norm_single));

fprintf('----------- RESULTADOS LS (DOUBLE) ------------ \n')
fprintf('Condicionamento de A_ill: %.2e\n', cond(A_ill));
fprintf('Condicionamento de A_ill''*A_ill: %.2e\n', cond(A_ill'*A_ill));
fprintf('Erro relativo da estimação (LS): %.4e\n\n', erro_norm_double);
fprintf('Residuo de Ax (LS): %.4e\n\n', res_double);

fprintf('----------- RESULTADOS LS (SINGLE) ------------ \n')
fprintf('Condicionamento de A_ill: %.2e\n', cond(A_single));
fprintf('Condicionamento de A_ill''*A_ill: %.2e\n', cond(A_single'*A_single));
fprintf('Erro relativo da estimação (LS): %.4e\n\n', erro_norm_single);
fprintf('Residuo de Ax (LS): %.4e\n\n', res_single);

% Comparando as duas soluções
disp(table(x_norm_double,x_norm_single,...
    'VariableNames',{'x_estimado_double','x_estimado_single'}))