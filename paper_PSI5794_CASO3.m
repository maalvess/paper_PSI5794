% PARTE 2 - MATRIZ MAL-CONDICIONADA -> LS x QR x SVD

% Aqui os resultados esperados são similares, apesar da estabilidade numéri
% ca ser maior na QR e SVD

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

% --- SOLUÇÕES ---

% Eq. Normais
x_norm_A_ill = ((A_ill'*A_ill)) \ (A_ill'*b);
erro_norm_A_ill = (norm(x_real - x_norm_A_ill) / norm(x_real));
res_norm_x = norm(b - A_ill*x_norm_A_ill);

fprintf('----------- RESULTADOS LS ------------ \n')
fprintf('Condicionamento de A_ill: %.2e\n', cond(A_ill));
fprintf('Condicionamento de A_ill''*A_ill: %.2e\n', cond(A_ill'*A_ill));
fprintf('Erro relativo da estimação (LS): %.4e\n\n', erro_norm_A_ill);
fprintf('Erro em Ax (LS): %.4e\n\n', res_norm_x);

% QR
[Q, R] = qr(A_ill, 0); 
x_qr_A_ill = (R) \ (Q' * b);
erro_qr_A_ill = (norm(x_real - x_qr_A_ill) / norm(x_real));
res_qr_x = norm(b - A_ill*x_qr_A_ill);

fprintf('----------- RESULTADOS QR ------------ \n')
fprintf('Erro relativo da estimação (QR): %.4e\n\n', erro_qr_A_ill);
fprintf('Condicionamento de R: %.2e\n', cond(R));
fprintf('Erro em Ax (QR): %.4e\n\n', res_qr_x);

% SVD

[U, S, V] = svd(A_ill, 'econ');
x_svd_A_ill = V * (S \ (U' * b)); 
erro_svd_A_ill = (norm(x_real - x_svd_A_ill) / norm(x_real));
res_svd_x = norm(b - A_ill*x_svd_A_ill);

fprintf('----------- RESULTADOS SVD ------------ \n')
fprintf('Erro relativo da estimação (SVD): %.4e\n\n', erro_svd_A_ill);
fprintf('Erro em Ax (SVD): %.4e\n\n', res_svd_x);

disp(table(x_real,...
    x_norm_A_ill,...
    x_qr_A_ill,...
    x_svd_A_ill))

fprintf('||xLS-xQR|| = %.4e\n',...
    norm(x_norm_A_ill-x_qr_A_ill));

fprintf('||xQR-xSVD|| = %.4e\n',...
    norm(x_qr_A_ill-x_svd_A_ill));

fprintf('||xLS-xSVD|| = %.4e\n',...
    norm(x_norm_A_ill-x_svd_A_ill));