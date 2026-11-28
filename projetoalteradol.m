1; % OBRIGATORIO: indica ao Octave que este arquivo eh um script com funcoes
% =====================================================================
% Projeto 2 -- Bit & Kelvin Engenharia de Sensores -> AgroSense IoT
% Calibracaoo de termistor NTC (10 kOhm, B = 3977 K)
% Integrantes: ...
% Versão do Octave: (rode 'version')   Dados: gerados por gerar_dados_bancada.m
% Como rodar: coloque este arquivo e gerar_dados_bancada.m na mesma pasta
%             e execute projeto2_principal no Octave.
% =====================================================================

% ------------------------- FUNÇÕES AUXILIARES -------------------------

function r2 = coef_R2(y, yhat)
    % coeficiente de determinação (na escala de y!)
     r2 = 1 - sum((y - yhat).^2) / sum((y - mean(y)).^2);
end

function e = rmse(y, yhat)
  e = sqrt(mean((y - yhat).^2));
end

%
function R = funcao_datasheet(tC)  %tarefa 1
  T = tC + 273.15;
  R = 10000 * exp(-14.6337 + 4791.842./T - 115334./T.^2 - 3.730535e6./T.^3);
end

function [x, it, hist] = bissecao(f, a, b, tol, maxit)    %funcao, extremos, tolerancia e max de iteracoes
  % hist: uma linha por iteração: [k, x_k, f(x_k), |x_k - x_{k-1}|]
  if f(a)*f(b) > 0, error('bissecao: f(a) e f(b) têm o mesmo sinal'); end %sem garantia de raiz no intervalo

  hist = zeros(0, 4);         % matriz pra guardar o histórico (k, xk, f(xk) e erro)
  xant = 0;                      % x anterior = 0 (não há erro na primeira iteração) -> xk

  for it = 1:maxit
    x = (a + b) / 2;          % calculo no ponto medio (novo x)
    hist(end+1, :) = [it, x, f(x), abs(x - xant)];    % adiciona uma linha na matriz e calcula o modulo do erro (xk - xk+1)

    if f(a) * f(x) <= 0   % atualiza o intervalo
      b = x;
    else
      a = x;
    end

    xant = x;                 % x vira o anterior (xk)

    if (b - a) / 2 <= tol * (1 + abs(x)) % se o intervalo for menor que a tolerancia encerra (critério relativo)
      break;

    end
  end
end


function [x, it, hist] = newton(f, df, x0, tol, maxit)        %funcao, derivada, x inicial, tolerancia e max de iteracoes
  % parada: |x_{k+1} - x_k| <= tol*(1 + |x_{k+1}|) ou maxit iterações

  hist = zeros(0, 4);     % iteração, xk, f(xk), erro
  x = x0;

  for it = 1:maxit

    xk = x - f(x) / df(x);      % metodo de newton (xk seria o novo e x o anterior)
    erro = abs(xk - x);         % modulo de xk+1 - xk

    hist(end+1, :) = [it, xk, f(xk), erro];
    x = xk;                      % atualiza o x

    if erro <= tol * (1 + abs(x))  % criterio de parada
      break;

    end
  end
end

function imprime_tabela(hist, titulo)
  printf('\n%s\n', titulo);
  printf('%4s %16s %14s %16s\n', 'k', 'x_k', 'f(x_k)', '|x_k - x_{k-1}|');
  for i = 1:rows(hist)
    printf('%4d %16.10f %14.3e %16.3e\n', hist(i,1), hist(i,2), hist(i,3), hist(i,4));
  end
end

function c = dif_divididas(x, y)
  % coeficientes do polinomio interpolador de Newton (diferenças divididas)
  x = x(:); y = y(:); n = numel(x);
  c = y;
  for j = 2:n
    for i = n:-1:j
      c(i) = (c(i) - c(i-1)) / (x(i) - x(i-j+1));
    end
  end
end

function p = avalia_newton(c, xn, t)
  % avaliação do polinomio de Newton por Horner generalizado
  n = numel(c);
  p = c(n) * ones(size(t));
  for k = n-1:-1:1
    p = p .* (t - xn(k)) + c(k);
  end
end

function faixas(err, tref, nome)
  % erro máximo e RMSE na faixa toda e nas sub-faixas pedidas no enunciado
  rotulos = {'toda faixa', '[-40,0)', '[0,50)', '[50,125]'};
  masc = {true(size(tref)), tref>=-40 & tref<0, tref>=0 & tref<50, tref>=50 & tref<=125};
  printf('%s\n', nome);
  for j = 1:4
    e = err(masc{j});
    printf('  %-12s erro max = %7.3f °C   RMSE = %7.3f °C\n', rotulos{j}, max(abs(e)), sqrt(mean(e.^2)));
  end
end

function Nadc = adc_de(tc, c, cb, R25, Rs, tol, maxit)
  % contagem do ADC (0..1023) para a temperatura tc (°C), resolvendo
  % o modelo de Steinhart-Hart inverso por Newton (chute do beta)
  Tk = tc + 273.15;
  f  = @(Lx) c(1) + c(2)*Lx + c(3)*Lx.^3 - 1/Tk;
  df = @(Lx) c(2) + 3*c(3)*Lx.^2;
  L0 = log(R25*exp((1/Tk - cb(1))/cb(2)));
  Ln = newton(f, df, L0, tol, maxit);
  R  = exp(Ln);
  Nadc = round(1023*R/(R + Rs));
end

% ============================ PROGRAMA PRINCIPAL (main) ============================
close all; clc;
tol = 1e-8; maxit = 100;             % regra R2
R25 = 10000; Rs = 10000;             % ohms
if ~exist('figuras', 'dir'), mkdir('figuras'); end

% gerar_dados_bancada.m -- gera dados_bancada.csv (t_ref em ◦C, R medido em ohms)

tC = (-40:5:125)'; % temperaturas da bancada (◦C)
T = tC + 273.15; % em kelvin
R25 = 10000; % ohms
Rnom = R25 * exp(-14.6337 + 4791.842./T - 115334./T.^2 - 3.730535e6./T.^3);
randn("state", 2026); % SEMENTE FIXA: não alterem
R_med = Rnom .* (1 + 0.002*randn(size(Rnom))); % resistência medida
tC_ref = tC + 0.05*randn(size(tC)); % termômetro de referência
dlmwrite('dados_bancada.csv', [tC_ref, R_med], 'precision', '%.4f');


d = dlmread('dados_bancada.csv', ','); %carrega os dados na matriz d
tref = d(:,1);                     % temperatura de referência em °C
R = d(:,2);                     % resistência medida em ohms
T = tref + 273.15;              % transformar pra kelvin
n = numel(tref);
ybeta = 1 ./ T;                     % y = 1/T (modelos beta e Steinhart-Hart)
xbeta = log(R / R25);               % x = ln(R/R25) (modelo beta)
L      = log(R);                     % L = ln(R) (Steinhart-Hart e polinômio)
printf('Dados carregados: %d pares, de %g a %g °C\n', n, min(tref), max(tref));

%% ===================== TAREFA 1 -- Conhecer os dados =====================

printf('\n===== TAREFA 1 =====\n');
% (a) testas os valores 0, 25 e 100

  printf('Teste dos valores: \n')
  printf('R(%3d °C) pela fórmula do datasheet = %.1f ohms\n', 0, funcao_datasheet(0));
  printf('R(%3d °C) pela fórmula do datasheet = %.1f ohms\n', 25, funcao_datasheet(25));
  printf('R(%3d °C) pela fórmula do datasheet = %.1f ohms\n', 100, funcao_datasheet(100));

% (b) R x t em escala logarítmica

t = linspace(-40, 125, 500)'; %coluna com 500 pontos igualmente espacados entre -40 e 125
rt = funcao_datasheet(t); %calcula a res. para todos esses pontos

figure; semilogy(tref, R, 'o', t, rt, '-'); grid on; %grafico com eixo vertical na escala logaritimica(semilogy)
xlabel('Temperatura t (°C)');
ylabel('Resistência R (Ohm)');
legend('bancada (medido)', 'datasheet', 'location', 'northeast');
title('Tarefa 1(b): R × t (escala log)');
print('-dpng', 'figuras/t1b_R_vs_t.png');

%colocar no relatorio Quantas ordens de grandeza R varia de −40 °C a 125 °C

% (c) grafico 1/T x ln R
figure; plot(L, 1./T, '.'); grid on;
xlabel('ln(R)  (ln(Ohm)');
ylabel('1/T  (1/K)');
title('Tarefa 1(c): 1/T × ln R');
print('-dpng', 'figuras/t1c_invT_vs_lnR.png');

%colocar no relatorio O que vocês observam? Por que isso sugere o modelo beta?


%% ===================== TAREFA 2 -- Modelo beta à mão =====================

printf('\n===== TAREFA 2 -- modelo beta (pontos de 25 a 85 °C) =====\n');
m  = (tref >= 25) & (tref <= 85); %pegando os pontos entre 25 e 85
xm = xbeta(m);
ym = ybeta(m);
nm = numel(xm); %numero de pontos

% (a) somas e sistema 2x2 das equações normais

s0 = sum(xm); %somatorio dos x
s1 = sum(xm.^2); %somatorio dos x2
y0 = sum(ym);   %somatorio dos y
y1 = sum(xm.*ym); %somatorio dos xy

%colocar no relatorio (Escrevam no relatório o sistema 2 × 2 das equações normais com os valores numéricos dassomas, resolvam com \ e confiram com A\y.)


printf('Somas: n = %d, Σx = %.6g, Σx² = %.6g, Σy = %.6g, Σxy = %.6g\n', nm, s0, s1, y0,y1);
printf('Sistema:  [ %.6g  %.6g ] [c1]   [ %.6g ]\n', nm, s0, y0);
printf('          [ %.6g  %.6g ] [c2] = [ %.6g ]\n', s0, s1, y1);

% resolução com \ e conferência com A\y
A  = [ones(nm,1), xm]; %coluna de 1 (phi1) que multiplica c1 e uma coluna de x (phi2) que multiplica c2 (matriz do metodo)

resMMQ = (A'*A) \ (A'*ym);     % equações normais
resOctave = A \ ym;            % conferência

printf('c1 = %.6g, c2 = %.6g   (diferença p/ A\\y: %.1e)\n', resMMQ(1), resMMQ(2), norm(resMMQ - resOctave));
%relatorio o o

% (b) beta e T25 implícito
printf('beta = %.4g K (nominal 3977 K),  T25 implícito = %.4g °C\n', 1/resMMQ(2), 1/resMMQ(1) - 273.15);
%relatorio pra falar se faz sentido

% (c) erro desse modelo em todos os 34 pontos

erroMMQ = 1./(resMMQ(1) + resMMQ(2)*xbeta) - 273.15 - tref; %calcula c1 + c2x e inverte, transformando em celsius e calcula o erro (dif das temp)

figure; plot(tref, erroMMQ, '.-');
grid on;
xlabel('Temperatura de referência [°C]');
ylabel('Erro (modelo − referência) [°C]');
title('Tarefa 2(c): erro do modelo beta ajustado em 25 a 85 °C');
print('-dpng', 'figuras/t2c_erro_beta25.png');

% (d) mesmo modelo com os 34 pontos
Abeta = [ones(n,1), xbeta]; %matriz do metodo versao beta
mmqBeta = Abeta \ ybeta;
printf('Beta com 34 pontos: beta = %.4g K, T25 = %.4g °C\n', 1/mmqBeta(2), 1/mmqBeta(1) - 273.15);

%% ===================== TAREFA 3 -- Comparar os três modelos ==============
printf('\n===== TAREFA 3 -- comparação dos modelos (34 pontos) =====\n');
% Modelo beta (34 pontos)
erroBeta = 1./(Abeta*mmqBeta) - 273.15 - tref;

% Steinhart-Hart: 1/T = c1 + c2 L + c3 L^3
matrizSH = [ones(n,1), L, L.^3];
resSH = matrizSH \ ybeta;
erroSH = 1./(matrizSH*resSH) - 273.15 - tref;

% Polinômio de grau 3 em L, dando t em °C diretamente: t = c1 + c2 L + c3 L^2 + c4 L^3
matrizPol = [ones(n,1), L, L.^2, L.^3];
resPol = matrizPol \ tref;
erroPol = matrizPol*resPol - tref;

printf('Coeficientes:\n');
printf('Beta: %.4g  %.4g            -> 2 coeficientes\n', mmqBeta(1), mmqBeta(2));
printf('Steinhart-Hart: %.4g  %.4g  %.4g  -> 3 coeficientes\n', resSH(1), resSH(2), resSH(3));
printf('Polinômio em L: %.4g  %.4g  %.4g  %.4g -> 4 coeficientes\n', resPol(1), resPol(2), resPol(3), resPol(4));
printf('\n');

faixas(erroBeta, tref, 'Beta (2 coef.):');
faixas(erroSH, tref, 'Steinhart-Hart (3 coef.):');
faixas(erroPol, tref, 'Polinômio em L (4 coef.):');

figure; plot(tref, erroBeta, '.-', tref, erroSH, '.-', tref, erroPol, '.-'); grid on;
xlabel('Temperatura [°C]');
ylabel('Erro [°C]');
legend('beta', 'Steinhart-Hart', 'polinômio em L', 'location', 'best');
title('Tarefa 3: erro dos três modelos');
print('-dpng', 'figuras/t3_erros_modelos.png');

%% ===================== TAREFA 4 -- Problema inverso (alarmes) ============
printf('\n===== TAREFA 4 -- alarmes do firmware (Steinhart-Hart) =====\n');
alarmes = [-18, 121];
for ta = alarmes
  Tk = ta + 273.15;
  f  = @(Lx) resSH(1) + resSH(2)*Lx + resSH(3)*Lx.^3 - 1/Tk;     % f(L) = 0
  df = @(Lx) resSH(2) + 3*resSH(3)*Lx.^2;                      % f'(L)
  % chute inicial: solução analítica do modelo beta (isolando ln R)
  L0 = log(R25*exp((1/Tk - mmqBeta(1))/mmqBeta(2)));
  % bissecção no intervalo R em [100, 1e6] ohms -> L em [ln 100, ln 1e6]
  [Lb, itb, hb] = bissecao(f, log(100), log(1e6), tol, maxit);
  [Ln, itn, hn] = newton(f, df, L0, tol, maxit);
  imprime_tabela(hb, sprintf('Bissecção, ta = %g °C', ta));
  imprime_tabela(hn, sprintf('Newton, ta = %g °C, chute L0 = %.6f (beta)', ta, L0));
  printf('ta = %g °C: bissecção %d iterações, Newton %d iterações\n', ta, itb, itn);
  Rala = exp(Ln);
  printf('  R = %.1f ohms,  NADC = %d   (bissecção: R = %.1f ohms)\n', ...
         Rala, round(1023*Rala/(Rala + Rs)), exp(Lb));
  % (e) sensibilidade: contagens do ADC por 1 °C perto do alarme
  Nm = adc_de(ta - 0.5, resSH, mmqBeta, R25, Rs, tol, maxit);
  Np = adc_de(ta + 0.5, resSH, mmqBeta, R25, Rs, tol, maxit);
  printf('  Sensibilidade: %d contagens do ADC por 1 °C (entre %g-0.5 e %g+0.5 °C)\n', ...
         abs(Np - Nm), ta, ta);
end

%% ===================== TAREFA 5 -- Interpolação × MMQ ====================
printf('\n===== TAREFA 5 -- interpolação × mínimos quadrados =====\n');
% (a) calibração de 3 pontos (-20, 25 e 80 °C): sistema 3x3 exato
alvo3 = [-20 25 80];
i3 = zeros(1,3);
for j = 1:3
  [~, i3(j)] = min(abs(tref - alvo3(j)));   % ponto da bancada mais próximo
end
A3   = [ones(3,1), L(i3), L(i3).^3];
c3p  = A3 \ ybeta(i3);
err_3p = 1./(matrizSH*c3p) - 273.15 - tref;
printf('Calibração 3 pontos (t_ref usados: %s °C)\n', mat2str(tref(i3)', 3));
printf('  erro máx nos 34 pontos = %.3f °C   (MMQ com 34 pontos, Tarefa 3: %.3f °C)\n', ...
       max(abs(err_3p)), max(abs(erroSH)));
% (b) interpolador de Newton de grau 11 (12 pontos), t em função de L
idx  = round(linspace(1, n, 12));
fora = setdiff(1:n, idx);
ck   = dif_divididas(L(idx), tref(idx));
err_int = avalia_newton(ck, L(idx), L(fora)) - tref(fora);
printf('Interpolador (grau 11): erro máx nos %d pontos fora = %.3f °C\n', numel(fora), max(abs(err_int)));
% (c) gráfico numa malha fina, um pouco além da faixa dos dados
Lmin = min(L); Lmax = max(L); dL = Lmax - Lmin;
Lf = linspace(Lmin - 0.1*dL, Lmax + 0.1*dL, 500)';
Tf_int = avalia_newton(ck, L(idx), Lf);
Tf_sh  = 1./(resSH(1) + resSH(2)*Lf + resSH(3)*Lf.^3) - 273.15;
figure;
plot(L, tref, 'ko', L(idx), tref(idx), 'r*', Lf, Tf_int, '.-', Lf, Tf_sh, '.--');
grid on; ylim([-60 140]);
xlabel('L = ln(R)  [ln(\Omega)]'); ylabel('Temperatura [°C]');
legend('dados (34)', '12 pontos do interpolador', 'interpolador grau 11', ...
       'MMQ Steinhart-Hart', 'location', 'best');
title('Tarefa 5: interpolação × MMQ');
print('-dpng', 'figuras/t5_interp_vs_mmq.png');

%% ===================== TAREFA 6 -- Recomendação ==========================
% Tarefa 6 é texto (sumário executivo). Use os números impressos acima:
% modelo do firmware, nº de coeficientes, erros por faixa, NADC dos alarmes.

%% ===================== APROFUNDAMENTO (escolham 2 de 3) ==================
printf('\n===== APROFUNDAMENTO =====\n');

% A2.1 -- MMQ ponderado com w = T^4 (erro em temperatura)
w  = (T/mean(T)).^4;                 % reescala para melhorar o condicionamento
sw = sqrt(w);
cw = (sw.*matrizSH) \ (sw.*ybeta);   % equivale a (matrizSH'*W*matrizSH) \ (matrizSH'*W*ybeta)
err_w = 1./(matrizSH*cw) - 273.15 - tref;
faixas(erroSH, tref, 'A2.1 -- Steinhart-Hart SEM pesos:');
faixas(err_w, tref, 'A2.1 -- Steinhart-Hart COM pesos T^4:');

% A2.2 -- quantos pontos de calibração são necessários?
nset   = [3 4 5 6 8 10 12];
erro_n = zeros(size(nset));
for q = 1:numel(nset)
  k   = nset(q);
  itr = round(linspace(1, n, k));    % pontos "de fábrica"
  tst = setdiff(1:n, itr);           % pontos de teste
  cq  = matrizSH(itr,:) \ ybeta(itr);
  erro_n(q) = max(abs(1./(matrizSH(tst,:)*cq) - 273.15 - tref(tst)));
  printf('A2.2 -- n = %2d pontos: erro máx nos pontos de teste = %.3f °C\n', k, erro_n(q));
end
figure; plot(nset, erro_n, '.-'); grid on;
xlabel('Número de pontos de calibração n'); ylabel('Erro máximo nos pontos de teste [°C]');
title('A2.2: erro máximo × n');
print('-dpng', 'figuras/a22_erro_vs_n.png');

% A2.3 -- modelo completo com L^2 e análise de resíduos
Af    = [ones(n,1), L, L.^2, L.^3];  % 1/T = c1 + c2 L + c3 L^2 + c4 L^3
cf    = Af \ ybeta;
err_f = 1./(Af*cf) - 273.15 - tref;
printf('A2.3 -- erro máx: beta %.3f °C | Steinhart-Hart %.3f °C | completo %.3f °C\n', ...
       max(abs(erroBeta)), max(abs(erroSH)), max(abs(err_f)));
printf('  coeficientes do modelo completo: %.4g  %.4g  %.4g  %.4g\n', cf(1), cf(2), cf(3), cf(4));
figure;
subplot(3,1,1); plot(tref, erroBeta, '.-'); grid on; ylabel('beta [°C]');
title('A2.3: resíduos (erro) dos três modelos');
subplot(3,1,2); plot(tref, erroSH, '.-'); grid on; ylabel('Steinhart-Hart [°C]');
subplot(3,1,3); plot(tref, err_f, '.-'); grid on;
ylabel('completo [°C]'); xlabel('Temperatura de referência [°C]');
print('-dpng', 'figuras/a23_residuos.png');

printf('\nFim. Figuras salvas em ./figuras.\n');
