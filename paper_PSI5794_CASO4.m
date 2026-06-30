% PARTE 2 - MATRIZ hiper MAL-CONDICIONADA + QR%
% O objetivo deste código é mostrar a maior estabilidade usando QR quando o
% número de condicionamento da matriz é elevado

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

fprintf('rank da matriz Mal-condicionada: %.4e\n\n', rank(A_ill));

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

disp(table(...
    x_real,...
    x_norm_A_ill,...
    x_qr_A_ill))


epss = 10.^-(2:10);

for k = 1:length(epss)

    e = epss(k);

    A2 = A;
    A2(:,4) = A(:,1) + e*A(:,4);

    b = A2*x_real + ruido;

    % LS

    x_ls = (A2'*A2)\(A2'*b);

    % QR

    [Q,R]=qr(A2,0);

    x_qr = R\(Q'*b);

    erro_ls(k)=norm(x_real-x_ls)/norm(x_real);

    erro_qr(k)=norm(x_real-x_qr)/norm(x_real);

    condA(k)=cond(A2);

end

loglog(condA, erro_ls, '-o', 'LineWidth', 2)
hold on
loglog(condA, erro_qr, '-*', 'LineWidth', 2)

grid on

xlabel('Número de condicionamento \kappa(A)')
ylabel('Erro relativo em x')
legend('Equações Normais','QR','Location','northwest')