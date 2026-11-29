================================================================================
PROJETO 2: CALIBRANDO UM SENSOR DE TEMPERATURA PARA IoT
Consultoria: Bit & Kelvin Engenharia de Sensores
Cliente:     AgroSense IoT Ltda.
Disciplina:  Cálculo Numérico - Prof. Rafael Figueiredo
Data:        29/11/2026
================================================================================

1. EQUIPE E PAPÉIS
--------------------------------------------------------------------------------
- Ana Luisa Lisboa Moura         (Gerente de projeto)
- Antônio Coutinho Abreu Veloso  (Analista numérico)
- Guilherme de Souza Mota        (Analista numérico)
- Yanna Himawari O. Tanigawa     (Redatora)

2. ORIGEM E DESCRIÇÃO DOS DADOS (REGRAS R3, R4 E R7)
--------------------------------------------------------------------------------
- Fonte de referência: Folha de dados (datasheet) do fabricante Vishay
  Intertechnology, modelo NTCLE100E3103 (termistor NTC de 10 kΩ a 25 °C,
  com B_25/85 = 3977 K).
- Documento: NTCLE100E3 - NTC Thermistors, Radial Leaded (Doc. 29049).
- Endereço eletrônico: https://www.vishay.com/docs/29049/ntcle100.pdf
- Data de acesso: 28/11/2026.

- Natureza e geração dos dados:
  Os dados utilizados não provêm de ensaio físico em laboratório, mas sim de uma
  bancada de testes simulada a partir da equação de alta precisão do datasheet
  (com A = -14,6337; B = 4791,842; C = -115334; D = -3,730535e6).
  Para simular erros experimentais de fábrica, foram adicionados:
    * Ruído relativo gaussiano de desvio-padrão 0,2% na resistência medida (R);
    * Ruído gaussiano de desvio-padrão 0,05 °C na temperatura de referência.
  Foi utilizada a semente fixa randn("state", 2026) no GNU Octave 8.4.0 para
  garantir total reprodutibilidade. Nenhum ponto foi excluído.

- Estrutura do arquivo 'dados_bancada.csv':
  * Formato: CSV numérico sem cabeçalho (34 linhas x 2 colunas).
  * Coluna 1: Temperatura de referência t_ref (em °C), variando nominalmente
              de -40 °C a 125 °C em passos de 5 °C.
  * Coluna 2: Resistência medida R (em ohms, Ω), variando de 339,0 Ω a
              332.042,7 Ω.

3. ARQUIVOS ENTREGUES NO PACOTE
--------------------------------------------------------------------------------
- projeto2_principal.m   : Script principal em Octave que executa todas as
                           tarefas (1 a 6) e aprofundamentos (A2.1, A2.2, A2.3),
                           imprime tabelas e gera todos os gráficos.
- gerar_dados_bancada.m  : Script fornecedor dos dados simulados (gera o
                           arquivo dados_bancada.csv com a semente 2026).
- dados_bancada.csv      : Conjunto de 34 pares (t_ref, R) utilizado nas análises.
- LEIAME.txt             : Este arquivo de documentação e instruções.
- figuras/               : Diretório onde são salvas as 7 figuras em PNG.
- Relatorio_Tecnico.pdf  : Relatório técnico completo entregue à AgroSense.
- Apresentacao.pdf       : Slides da apresentação executiva.

4. REQUISITOS DE SOFTWARE
--------------------------------------------------------------------------------
- Ferramenta: GNU Octave (versão 6.0 ou superior).
- Versão utilizada no desenvolvimento e testes: GNU Octave 8.4.0.
- Não são necessários pacotes externos adicionais (apenas funções nativas).

5. COMO EXECUTAR O CÓDIGO
--------------------------------------------------------------------------------
1. Certifique-se de que os arquivos 'projeto2_principal.m' e 'dados_bancada.csv'
   estejam na mesma pasta de trabalho.
2. Abra o terminal (ou a janela de comandos do GNU Octave) nessa pasta.
3. Para rodar toda a análise e gerar as tabelas e gráficos, execute:
      octave --no-gui projeto2_principal.m
   (Ou, dentro da interface gráfica do Octave, digite: projeto2_principal)

- O que o script faz automaticamente:
  * Cria a pasta 'figuras/' (caso ainda não exista);
  * Salva na pasta 'figuras/' os 7 gráficos do relatório técnico:
      - tarefa1b_R_vs_t.png
      - tarefa1c_invT_vs_lnR.png
      - tarefa2c_erro_beta_25_85.png
      - tarefa3_erros_tres_modelos.png
      - tarefa5_interp_vs_mmq.png
      - a22_erro_max_vs_n.png
      - a23_residuos_modelos.png
  * Imprime no console todas as verificações, sistemas normais, coeficientes,
    métricas de erro (na escala original em °C), tabelas de iterações (Newton
    e Bissecção), análise de sensibilidade do ADC e resultados dos tópicos de
    aprofundamento.

- Caso deseje regerar o arquivo 'dados_bancada.csv' do zero:
  Execute:
      octave --no-gui gerar_dados_bancada.m
  (Atenção: não altere a semente randn("state", 2026) no código para manter a
  reprodutibilidade dos resultados apresentados no relatório).