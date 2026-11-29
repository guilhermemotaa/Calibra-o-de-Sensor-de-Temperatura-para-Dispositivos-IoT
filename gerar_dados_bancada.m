% gerar_dados_bancada.m -- gera dados_bancada.csv (t_ref em ºC, R medido em ohms)
tC = (-40:5:125)'; % temperaturas da bancada (ºC)
T = tC + 273.15; % em kelvin
R25 = 10000; % ohms
Rnom = R25 * exp(-14.6337 + 4791.842./T - 115334./T.^2 - 3.730535e6./T.^3);
randn("state", 2026); % SEMENTE FIXA: não alterem
R_med = Rnom .* (1 + 0.002*randn(size(Rnom))); % resistência medida
tC_ref = tC + 0.05*randn(size(tC)); % termômetro de referência
dlmwrite('dados_bancada.csv', [tC_ref, R_med], 'precision', '%.4f');
