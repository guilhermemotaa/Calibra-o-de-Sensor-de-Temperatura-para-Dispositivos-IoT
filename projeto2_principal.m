1; % OBRIGATÓRIO: indica ao Octave que este arquivo é um script com funções
% ---------------------------------------------------------------------
% Projeto 2 -- Bit & Kelvin Engenharia de Sensores para AgroSense IoT Ltda.
% Integrantes: Ana Luiza Lisboa Moura, Antônio Coutinho Abreu Veloso,
%              Guilherme de Souza Mota, Yanna Himawari O. Tanigawa
% Versão do Octave: 8.4.0
% Dados baixados em: 28/11/2026 (simulados via gerar_dados_bancada.m, semente 2026)
% ---------------------------------------------------------------------

% -------------------- FUNÇÕES AUXILIARES --------------------

function r2 = coef_R2(y, yhat)
  % coeficiente de determinação (na escala de y!)
  r2 = 1 - sum((y - yhat).^2) / sum((y - mean(y)).^2);
end

function e = rmse(y, yhat)
  e = sqrt(mean((y - yhat).^2));
end

function [x, it, hist] = bissecao(f, a, b, tol, maxit)
  % hist: uma linha por iteração: [k, x_k, f(x_k), (b-a)/2]
  fa = f(a); fb = f(b);
  if fa*fb > 0, error('f(a) e f(b) têm o mesmo sinal'); end
  hist = [];
  for it = 1:maxit
    x = (a + b)/2;
    fx = f(x);
    hist(end+1, :) = [it, x, fx, (b - a)/2];
    if (b - a)/2 <= tol*(1 + abs(x))
      break;
    end
    if fa*fx <= 0
      b = x; fb = fx;
    else
      a = x; fa = fx;
    end
  end
end

function [x, it, hist] = newton(f, df, x0, tol, maxit)
  % parar quando |x_{k+1} - x_k| <= tol*(1 + |x_{k+1}|) ou it == maxit
  x = x0;
  hist = [0, x0, f(x0), NaN];
  for it = 1:maxit
    xnew = x - f(x)/df(x);
    dif = abs(xnew - x);
    x = xnew;
    hist(end+1, :) = [it, x, f(x), dif];
    if dif <= tol*(1 + abs(x))
      break;
    end
  end
end

function c = dif_divididas(x, y)
  % coeficientes do polinômio interpolador de Newton
  n = numel(x);
  c = y(:);
  for j = 2:n
    for i = n:-1:j
      c(i) = (c(i) - c(i-1)) / (x(i) - x(i-j+1));
    end
  end
end

function v = avalia_newton(c, xn, t)
  % avalia o polinômio de Newton nos pontos t (esquema de Horner)
  n = numel(c);
  v = c(n)*ones(size(t));
  for k = n-1:-1:1
    v = c(k) + (t - xn(k)) .* v;
  end
end

% -------------------- PROGRAMA PRINCIPAL --------------------
close all; clc;
if ~exist('figuras', 'dir'), mkdir('figuras'); end
tol = 1e-8; maxit = 100; % regra R2

R25 = 10000; % ohms
Rs  = 10000; % ohms (divisor de tensão)

% Tarefa 1 -- dados
d = dlmread('dados_bancada.csv', ',');
tref = d(:,1); % temperatura de referência (°C)
R    = d(:,2); % resistência medida (ohms)
n    = numel(tref);
tnom = (-40:5:125)';

Tk   = tref + 273.15; % temperatura absoluta (K)
L    = log(R);        % ln R
x    = log(R / R25);  % ln(R/R25)
yinv = 1 ./ Tk;       % 1/T (K^-1)

% Sub-faixas para análise de erro
r1 = tnom < 0;
r2 = tnom >= 0 & tnom < 50;
r3 = tnom >= 50;

printf('=== Tarefa 1: Dados ===\n');
Rdatasheet = @(t) R25 * exp(-14.6337 + 4791.842./(t+273.15) ...
                  - 115334./(t+273.15).^2 - 3.730535e6./(t+273.15).^3);
for t0 = [-40 0 25 100 125]
  printf('R_datasheet(%4g °C) = %.2f ohms\n', t0, Rdatasheet(t0));
end
printf('Variação de R: %.2f ordens de grandeza\n\n', log10(max(R)/min(R)));

figure('visible', 'off');
semilogy(tref, R, 'o'); grid on;
xlabel('Temperatura de referência (°C)');
ylabel('Resistência R (Ω)');
title('Resistência do sensor em função da temperatura');
print('-dpng', 'figuras/tarefa1b_R_vs_t.png');

figure('visible', 'off');
plot(L, yinv, '.'); grid on;
xlabel('ln R (R em Ω)');
ylabel('1/T (K^{-1})');
title('Inverso da temperatura absoluta em função de ln R');
print('-dpng', 'figuras/tarefa1c_invT_vs_lnR.png');

% Tarefa 2 -- equações normais (modelo beta)
printf('=== Tarefa 2: Modelo Beta ===\n');
sel = tnom >= 25 & tnom <= 85;
A2 = [ones(sum(sel), 1), x(sel)];
y2 = yinv(sel);
c2b = (A2' * A2) \ (A2' * y2);
c2b_conf = A2 \ y2;

printf('Sistema 25 a 85 °C (n = %d):\n', sum(sel));
printf('[%d  %.4f; %.4f  %.4f] [c1; c2] = [%.7f; %.7f]\n', ...
       sum(sel), sum(x(sel)), sum(x(sel)), sum(x(sel).^2), sum(y2), sum(x(sel).*y2));
printf('c1 = %.4g, c2 = %.4g (diferença p/ A\\y: %.1e)\n', ...
       c2b(1), c2b(2), norm(c2b - c2b_conf));

beta25 = 1 / c2b(2);
T25    = 1 / c2b(1) - 273.15;
Tm2b   = 1 ./ (c2b(1) + c2b(2)*x) - 273.15;
e2b    = Tm2b - tref;
printf('Ajuste 25-85 °C: beta = %.4g K, T25 = %.4g °C | erro max = %.2f °C, RMSE = %.2f °C\n', ...
       beta25, T25, max(abs(e2b)), rmse(tref, Tm2b));

figure('visible', 'off');
plot(tref, e2b, '.-'); grid on;
xlabel('Temperatura de referência (°C)');
ylabel('Erro T_{modelo} - t_{ref} (°C)');
title('Erro do modelo beta ajustado entre 25 e 85 °C');
print('-dpng', 'figuras/tarefa2c_erro_beta_25_85.png');

% Ajuste beta com os 34 pontos
A2d = [ones(n, 1), x];
c2d = (A2d' * A2d) \ (A2d' * yinv);
Tm2d = 1 ./ (c2d(1) + c2d(2)*x) - 273.15;
e2d  = Tm2d - tref;
printf('Ajuste 34 pts:   beta = %.4g K, T25 = %.4g °C | erro max = %.2f °C, RMSE = %.2f °C\n\n', ...
       1/c2d(2), 1/c2d(1) - 273.15, max(abs(e2d)), rmse(tref, Tm2d));

% Tarefa 3 -- comparação dos três modelos (34 pontos)
printf('=== Tarefa 3: Comparação dos Modelos ===\n');
Tm_b = Tm2d;
e_b  = e2d;

Ash = [ones(n, 1), L, L.^3];
csh = (Ash' * Ash) \ (Ash' * yinv);
Tm_sh = 1 ./ (Ash * csh) - 273.15;
e_sh  = Tm_sh - tref;

Ap = [ones(n, 1), L, L.^2, L.^3];
cp = (Ap' * Ap) \ (Ap' * tref);
Tm_p = Ap * cp;
e_p  = Tm_p - tref;

printf('Beta:           c1 = %.4g, c2 = %.4g\n', c2d(1), c2d(2));
printf('Steinhart-Hart: c1 = %.4g, c2 = %.4g, c3 = %.4g\n', csh(1), csh(2), csh(3));
printf('Polinômio:      c1 = %.4g, c2 = %.4g, c3 = %.4g, c4 = %.4g\n', cp(1), cp(2), cp(3), cp(4));
printf('Cond(A''*A): SH = %.2e | Polinômio = %.2e (dif. A\\y: %.1e)\n\n', ...
       cond(Ash'*Ash), cond(Ap'*Ap), norm(cp - Ap\tref));

modelos = {'Beta', 'Steinhart-Hart', 'Polinômio'};
Tmods   = {Tm_b, Tm_sh, Tm_p};
erros   = {e_b, e_sh, e_p};
printf('%-15s %8s %8s | %8s %8s | %8s %8s | %8s %8s\n', ...
       'Modelo', 'max_tot', 'RMSE_tot', 'max<0', 'RMSE<0', 'max0-50', 'RMSE0-50', 'max>=50', 'RMSE>=50');
for k = 1:3
  e  = erros{k};
  Tm = Tmods{k};
  printf('%-15s %8.3f %8.3f | %8.3f %8.3f | %8.3f %8.3f | %8.3f %8.3f\n', ...
         modelos{k}, max(abs(e)), rmse(tref, Tm), ...
         max(abs(e(r1))), rmse(tref(r1), Tm(r1)), ...
         max(abs(e(r2))), rmse(tref(r2), Tm(r2)), ...
         max(abs(e(r3))), rmse(tref(r3), Tm(r3)));
end
printf('\n');

figure('visible', 'off');
plot(tref, e_b, '.-', tref, e_sh, '.-', tref, e_p, '.-'); grid on;
xlabel('Temperatura de referência (°C)');
ylabel('Erro (°C)');
legend('Beta (2 coef.)', 'Steinhart-Hart (3 coef.)', 'Polinômio (4 coef.)', 'location', 'northwest');
title('Erro dos três modelos em função da temperatura');
print('-dpng', 'figuras/tarefa3_erros_tres_modelos.png');

% Tarefa 4 -- zeros de funções (alarmes do firmware)
printf('=== Tarefa 4: Alarmes do Firmware ===\n');
c1 = csh(1); c2 = csh(2); c3 = csh(3);
dfL = @(Lv) 3*c3*Lv.^2 + c2;

% Conferência da derivada em L = 9 por diferença central
h = 1e-5;
f_teste = @(Lv) c3*Lv.^3 + c2*Lv + c1;
printf("Conferência derivada em L=9: analítica = %.4g, dif. central = %.4g\n\n", ...
       dfL(9), (f_teste(9+h) - f_teste(9-h))/(2*h));

alarmes = [-18, 121];
dt_vec  = [-0.5, 0.5];

for j = 1:2
  ta  = alarmes(j);
  Tak = ta + 273.15;
  f   = @(Lv) c3*Lv.^3 + c2*Lv + c1 - 1/Tak;

  L0 = log(R25) + (1/Tak - c2d(1)) / c2d(2); % chute do modelo beta
  aB = log(100); bB = log(1e6);

  [xb, itb, hb] = bissecao(f, aB, bB, tol, maxit);
  [xn, itn, hn] = newton(f, dfL, L0, tol, maxit);

  Rn = exp(xn);
  Nn = round(1023 * Rn / (Rn + Rs));
  printf('Alarme %g °C -> L = %.6f, R = %.2f ohms, N_ADC = %d (chute beta R0 = %.1f ohms)\n', ...
         ta, xn, Rn, Nn, exp(L0));
  printf('Iterações: Newton = %d | Bissecção = %d\n', itn, itb);

  printf('Tabela Newton (k, x_k, f(x_k), |x_k - x_{k-1}|):\n');
  for r = 1:rows(hn)
    printf('  %2d  %.10f  %+.3e  %.3e\n', hn(r,1), hn(r,2), hn(r,3), hn(r,4));
  end
  printf('Tabela Bissecção (k, x_k, f(x_k), (b-a)/2):\n');
  for r = 1:rows(hb)
    printf('  %2d  %.10f  %+.3e  %.3e\n', hb(r,1), hb(r,2), hb(r,3), hb(r,4));
  end

  % Sensibilidade em ta +- 0.5 °C
  N_cont = zeros(1, 2);
  for jd = 1:2
    dt = dt_vec(jd);
    fk = @(Lv) c3*Lv.^3 + c2*Lv + c1 - 1/(ta + dt + 273.15);
    xk = newton(fk, dfL, L0, tol, maxit);
    Rk = exp(xk);
    N_cont(jd) = 1023 * Rk / (Rk + Rs);
    printf('  ta = %.1f °C -> N_ADC = %d (sem arredondar: %.2f)\n', ...
           ta + dt, round(N_cont(jd)), N_cont(jd));
  end
  printf('  Contagens por °C: %.2f\n\n', N_cont(2) - N_cont(1));
end

% Tarefa 5 -- interpolação vs mínimos quadrados
printf('=== Tarefa 5: Interpolação vs MMQ ===\n');
% 5(a) calibração com 3 pontos (-20, 25 e 80 °C)
i3  = [find(tnom == -20), find(tnom == 25), find(tnom == 80)];
A3  = [ones(3, 1), L(i3), L(i3).^3];
c3p = A3 \ yinv(i3);
Tm3 = 1 ./ (Ash * c3p) - 273.15;
e3  = Tm3 - tref;
faixa_mid = tnom >= -20 & tnom <= 80;
printf('5(a) 3 pontos: erro max total = %.2f °C | entre -20 e 80 °C = %.2f °C\n', ...
       max(abs(e3)), max(abs(e3(faixa_mid))));

% 5(b) interpolador de Newton grau 11 (12 pontos)
i12  = round(linspace(1, n, 12));
rest = setdiff(1:n, i12);
xn12 = L(i12);
yn12 = tref(i12);
cdd  = dif_divididas(xn12, yn12);

pred_rest  = avalia_newton(cdd, xn12, L(rest));
e_int_rest = pred_rest - tref(rest);
printf('5(b) Grau 11 (22 pts fora): erro max = %.2f °C | SH MMQ nos mesmos 22 pts = %.2f °C\n', ...
       max(abs(e_int_rest)), max(abs(e_sh(rest))));
for k = 1:numel(rest)
  printf('  t_ref = %6.2f °C | erro interp = %+6.2f °C | erro SH = %+6.3f °C\n', ...
         tref(rest(k)), e_int_rest(k), e_sh(rest(k)));
end
printf('\n');

span  = max(L) - min(L);
Lg    = linspace(min(L) - 0.1*span, max(L) + 0.1*span, 600)';
t_int = avalia_newton(cdd, xn12, Lg);
t_sh  = 1 ./ (csh(1) + csh(2)*Lg + csh(3)*Lg.^3) - 273.15;

figure('visible', 'off');
plot(L, tref, 'ko', Lg, t_int, '.-', Lg, t_sh, '.--');
ylim([-100, 250]); grid on;
xlabel('ln R (R em Ω)');
ylabel('Temperatura (°C)');
legend('Dados (34 pontos)', 'Interpolador grau 11 (12 nós)', 'Steinhart-Hart (MMQ)', 'location', 'north');
title('Interpolador de grau 11 vs. Steinhart-Hart por MMQ');
print('-dpng', 'figuras/tarefa5_interp_vs_mmq.png');

% Tarefa 6 -- verificação de precisão simples (float 32 bits) para firmware
csh_s = single(csh);
L_s   = single(L);
T_s   = 1 ./ (csh_s(1) + csh_s(2)*L_s + csh_s(3)*L_s.^3);
printf('=== Tarefa 6: Precisão simples (32 bits) ===\n');
printf('Diferença máxima float32 vs float64: %.1e K\n\n', max(abs(double(T_s) - (Tm_sh + 273.15))));

% Aprofundamento A2.1 -- MMQ ponderado (w = T^4)
printf('=== A2.1: MMQ Ponderado (w = T^4) ===\n');
w    = (Tk.^4) / max(Tk.^4);
W    = diag(w);
cw   = (Ash' * W * Ash) \ (Ash' * W * yinv);
Tm_w = 1 ./ (Ash * cw) - 273.15;
e_w  = Tm_w - tref;
printf('Coeficientes: c1 = %.4g, c2 = %.4g, c3 = %.4g\n', cw(1), cw(2), cw(3));
printf('Erro max = %.2f °C | RMSE total = %.3f °C (sub-faixas: %.3f, %.3f, %.3f °C)\n\n', ...
       max(abs(e_w)), rmse(tref, Tm_w), ...
       rmse(tref(r1), Tm_w(r1)), rmse(tref(r2), Tm_w(r2)), rmse(tref(r3), Tm_w(r3)));

% Aprofundamento A2.2 -- número de pontos de calibração
printf('=== A2.2: Número de pontos de calibração ===\n');
nlist  = [3 4 5 6 8 10 12];
emax_n = zeros(size(nlist));
for q = 1:numel(nlist)
  nn  = nlist(q);
  idx = round(linspace(1, n, nn));
  rr  = setdiff(1:n, idx);
  Aq  = [ones(nn, 1), L(idx), L(idx).^3];
  cq  = (Aq' * Aq) \ (Aq' * yinv(idx));
  Tq  = 1 ./ ([ones(numel(rr), 1), L(rr), L(rr).^3] * cq) - 273.15;
  emax_n(q) = max(abs(Tq - tref(rr)));
  printf('n = %2d -> erro max nos %2d pontos de teste = %.2f °C\n', nn, numel(rr), emax_n(q));
end
printf('\n');

figure('visible', 'off');
plot(nlist, emax_n, '.-'); grid on;
xlabel('Número de pontos de calibração n');
ylabel('Erro máximo nos pontos de teste (°C)');
title('Erro máximo em função do número de pontos de calibração');
print('-dpng', 'figuras/a22_erro_max_vs_n.png');

% Aprofundamento A2.3 -- modelo completo com L^2 e análise de resíduos
printf('=== A2.3: Modelo Completo (4 coef.) e Resíduos ===\n');
Ac   = [ones(n, 1), L, L.^2, L.^3];
cc   = (Ac' * Ac) \ (Ac' * yinv);
Tm_c = 1 ./ (Ac * cc) - 273.15;
e_c  = Tm_c - tref;
printf('Coeficientes: c1 = %.4g, c2 = %.4g, c3 = %.4g, c4 = %.4g\n', cc(1), cc(2), cc(3), cc(4));
printf('Erro max = %.2f °C | RMSE = %.3f °C\n', max(abs(e_c)), rmse(tref, Tm_c));
for i = 1:n
  printf('  %6.2f °C | R = %8.1f | beta = %+6.2f | SH3 = %+6.3f | SH4 = %+6.3f\n', ...
         tref(i), R(i), e2d(i), e_sh(i), e_c(i));
end

figure('visible', 'off');
subplot(3, 1, 1); plot(tref, e2d, '.-'); grid on; ylabel('Beta (°C)');
title('Resíduos dos modelos (°C)');
subplot(3, 1, 2); plot(tref, e_sh, '.-'); grid on; ylabel('SH 3 coef. (°C)');
subplot(3, 1, 3); plot(tref, e_c, '.-'); grid on; ylabel('SH 4 coef. (°C)');
xlabel('Temperatura de referência (°C)');
print('-dpng', 'figuras/a23_residuos_modelos.png');
