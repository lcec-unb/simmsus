# Próxima sessão: tempo de estrutura contra λ e φ, com e sem HI

Leia este arquivo inteiro e depois `docs/dev/SIMMSUS_2026_HANDOFF.md`, que tem
as convenções, o fluxo git e o roteiro completo. Ao fim da sessão, atualize o
handoff e substitua o conteúdo deste arquivo pelo plano da sessão seguinte.

**Se as simulações pararam (queda de energia), comece por
`docs/dev/RESTART_PLAN.md`**: estado da fila e comandos para retomar.

## Contexto imediato

- Concluídas: F0, F8 a F10, F12, F13, F16 e F19 a F24 (tags até
  `ablation-B17`). A última: ruído Browniano consistente com a HI (B17).
- As validações da magnetização e da sedimentação estão em `validation/`, com
  scripts e figuras. Os resultados estão no handoff, Fase C.
- README, `validation/`, `benchmarks_HPC/` e a formulação são textos para o
  usuário: não citar neles testes de desenvolvimento, tags ou correções.
- O PDF da formulação compila no servidor: `latexmk -pdf` em
  `docs/formulation/`.
- Resultados antigos com arranjo inicial aleatório partiam de aglomerados com
  sobreposição. Importa sobretudo para médias iniciais e simulações estáticas.
- Limites conhecidos da HI: sem rotação e sem stresslets (Fase E).

## Prioridade do autor (16/12/2026)

1. [feito] Varredura em λ em `campaigns/tau_M_lambda_rotating/`, com HI
   (`sweep_lambda_B16_hi`) e sem HI (`sweep_lambda_B16_nohi`). Extrair com `analyze_relaxation.py` o tempo de
   estrutura e o espectro (1, 2, 3 exponenciais) e comparar com e sem HI.
   - C_Q no referencial fixo cruza zero por causa da rotação do campo; o
     tempo de estrutura deve sair do referencial girante.
   - Referência exata para λ → 0: `isolated_dipole` (Fokker–Planck).
2. Ruído Browniano com B·Bᵀ = M na presença de HI: feito na B17, com Lanczos,
   e confirmado pela magnetização de equilíbrio com e sem HI.
3. [feito, `43db3ba`] Repetir a varredura com HI e o ruído corrigido, e comparar
   os três cenários, também por tipo de flutuação: `compare_scenarios.sh`,
   `plot_scenarios.gnu` e `results/` (README com as conclusões; resumo no
   handoff, seção 4, "τ(λ) nos três cenários").
4. Varredura em φ com o modelo completo em λ = 3 (escolha do autor, para o
   acoplamento entre HI e dipolos ficar claro), com e sem HI, nas mesmas
   sementes. Depois, conferir o tamanho da caixa em λ = 5 com N = 500.

As etapas 1, 3 e 4 rodam em fila com `run_all.sh` (`start` e `status`).

Convenções reforçadas pelo autor: manter a arquitetura original do código e
atualizar `docs/formulation/` a cada mudança. O espectro de relaxação de Q é a
linha científica e, ao mesmo tempo, o guia das correções do código.

Fila da campanha concluída em 22/12 às 22h (λ, φ e N = 500 analisados:
`43db3ba`, `c901727`, `267987f`). Em λ = 5 com HI, N = 500 dá τ = 1,05 ± 0,12
contra 1,59 ± 0,10 com N = 128; o diretor no plano cai de 1,71 para 0,73, os
outros modos concordam a ~1,5σ. N = 500 sem HI em λ = 5 concluído em 24/12: o
efeito da HI no diretor fora do plano não se confirma na caixa maior (razão
1,07 ± 0,19 contra 1,38 ± 0,15 com N = 128); a HI acelera o diretor no plano
(0,55 ± 0,09). Detalhes em `campaigns/tau_M_lambda_rotating/results/README.md`.

Esboço de artigo sobre o tempo de estrutura (25/12) em
`drafts/structure_time_article/` (pasta temporária): modelo com a origem de M^½
no ruído Browniano, métricas nemáticas e modos, figuras com ajustes exponenciais
(`scripts/make_figures.py`) e espectro com 2 exponenciais (+ constante para
λ ≥ 4,56).

Segunda versão do artigo (28/12) em `drafts/structure_time_article/v2/`, na
classe `cas-dc` do artigo de referência do autor: formulação com hipóteses,
métricas, método numérico com tabela completa de parâmetros e sementes,
validação sucinta, resultados com discussão (estrutura de pares g(r) e n_c,
hipótese de ativação, campo local no varrimento em φ, mecanismo da HI pela
mobilidade relativa dos pares) e dois apêndices. Novas figuras: esquemas do
sistema e dos modos (`scripts/schematics.py`), g(r)/n_c, difusividade de pares
RPY e validação. Tabela do espectro com c_fast e erros. Resumo, introdução e
conclusões ficam para o autor. Pendências marcadas em vermelho no PDF: tag ou
DOI da versão do SIMMSUS, referência do artigo companheiro.

Terceira versão (28/12) em `drafts/structure_time_article/v3/`, com as correções
do autor à v2: autores e afiliações do artigo companheiro (sem e-mails),
resumo do autor, figura 1(a) com a caixa e oito imagens periódicas e rótulos
de (b) sem cortes, rótulo "overlap" da figura 2 fora das curvas, símbolos
sempre cheios (setas marcam os tempos que são limites inferiores; N = 500 saiu
da figura 5 e fica só na tabela), SIMMSUS citado pelo GitHub com as tags
`ablation-B16`/`ablation-B17`, artigo companheiro "in publication". Questões
abertas para o autor: o resumo cita o campo como parâmetro variado e a
comparação com o tempo de relaxação da magnetização, que ainda não foram
feitos (há `magnetization_realizations.plt` nas rodadas); DOI via Zenodo
(fica para o autor, tarefa futura).

Para a v4 (28/12): varredura em α (1, 2, 3, 7, 10, 15) em λ = 3, φ = 0,15,
N = 128, 50 realizações, com e sem HI, na fila do `run_all.sh` desde 17h18
(executável B17; α = 5 é o caso phi_0.1500 das varreduras em φ); término
previsto na manhã de 29/12. Tempo de relaxação da magnetização no referencial
girante (`analyze_magnetization.py`) já calculado para todas as varreduras:
τ_M = 1,1 a 1,3 τ_Q′ (dipolo isolado: 0,258 contra 0,196, razão 1,32), ou
seja, magnetização e estrutura relaxam juntas; a separação de escalas que o
resumo do autor afirma só existe contra o tempo de uma partícula isolada
(τ_Q′/τ_M,iso até 6,7 em λ = 5) ou contra τ_B (até 2,6). O autor quer na v4
as três comparações (magnetização coletiva, dipolo isolado e τ_B) numa tabela
para φ alto, varredura em λ, com HI. Plano: ao fim da fila atual, acrescentar
ao `run_all.sh` o estágio `sweep_lambda_B17_hi_phi030` (φ = 0,30, HI, λ = 1,
5, 3,2222, 1,8889, 4,1111, 2,3333, sementes 1 a 6 como na varredura em λ;
λ = 3 já existe em phi_0.3000), ~12 h na GPU. v4 iniciada em
`drafts/structure_time_article/v4/` com o texto dos parâmetros reescrito por
varredura (α = 5 sempre que o campo é fixo, tabela de parâmetros com as quatro
varreduras e sementes); faltam os resultados novos.
Revisão do autor na v3 (`temp/v3_revised.pdf`, páginas 3 a 5) incorporada na
v4: Stokes ≪ 1, campo uniforme porque a caixa é um ponto do contínuo, citação de
Cunha e Hinch (1996), ressalva sobre o contato para λ > 2, novo título da §2.6,
parágrafos "Why it matters" e "Drift and equilibrium" removidos (a fig. 2 ficou
com uma frase; o argumento de equilíbrio foi para a §6.3 e o drift para o
parágrafo de integração). Pendente: verificar o modelo de contato em λ = 5
(por exemplo k_n dobrado), se o autor quiser.

Teste do contato (pedido do autor em 28/12; entra na fila depois da varredura
em φ = 0,30). Executáveis = tag ablation-B17 com `target_overlap` (src/time_step.f90)
trocado de 0,1 para 0,2 (contato mole, k_n ÷ 4) e 0,05 (duro, k_n × 4,4):
`git archive ablation-B17 src | tar -x -C <pasta>`, `sed` na linha
`real, parameter :: target_overlap = 0.1`, `make openacc`; copiar para
`sweep_bin/simmsus_B17_ov020.ex` e `simmsus_B17_ov005.ex` (conferido: λ = 5
dá k_n = 375 e 6550). Sem HI, φ = 0,15, contra `sweep_lambda_B16_nohi`:
- mole: λ = 1, 5, 3,2222, 1,8889, 4,1111 (sementes 1 a 5, as da referência), com
  o mesmo dt da referência e registro a cada 50 passos (~6,5 h);
- duro: λ = 5, 3,2222, 4,1111, com dt da referência ÷ 4 e registro a cada 200
  passos (mesmo intervalo de registro; em λ = 3,22 o dt limita k_n a uma
  sobreposição ~0,053; ~14 h).
Requer no `run.sh` duas opções aditivas (padrão = comportamento atual):
`DT_FROM=<varredura>` (lê o dt de `<varredura>/<pasta>/simmsus.log`) e
`SUBSTEPS=k` (dt ÷ k, registro × k); só editar quando a fila parar.
Feito em 29/12 08:31: opções no `run.sh`, três etapas no `run_all.sh`
(`sweep_lambda_B17_hi_phi030`, `sweep_contact_soft_B17_nohi`,
`sweep_contact_stiff_B17_nohi`), executáveis em `sweep_bin/`; fila reiniciada.
Previsão: φ = 0,30 ~22 h de 29/12, contato mole ~4 h e duro ~18 h de 30/12.

Varredura em α concluída (29/12 08:29) e analisada (relaxação + magnetização).
λ = 3, φ = 0,15 (α = 5 de `sweep_phi_*/phi_0.1500`), sem HI / com HI:
- τ_Q′ máximo em α ≈ 2 (0,62 / 0,59; α = 2 não chega a zero = limite inferior);
  0,45 / 0,42 em α = 1 e 0,15 / 0,18 em α = 15;
- τ_Q′/τ_Q,iso ≈ 1,9 a 2,6 em todos os α (o dipolo isolado no próprio campo);
- τ_M/τ_Q′ cresce quando o campo enfraquece: 1,07 em α = 15, 1,2 em α = 5,
  2,3 em α = 1 (τ_M ≈ 1,0 em α = 1 e 2: o desacoplamento aparece em campo
  fraco); τ_M/τ_M,iso ≈ 1,9 a 2,3;
- atraso de M: 65° em α = 1 (isolado 32°), 9° em α = 15.
Bug de análise a corrigir: `analyze_relaxation.py` grava `isolated_dipole.dat`
só para o α da última pasta; numa varredura em α deve gravar um por α (como
`analyze_magnetization.py`). τ_Q,iso(α) = 0,218, 0,239, 0,238, 0,196, 0,156,
0,117, 0,082 para α = 1, 2, 3, 5, 7, 10, 15.
(Corrigido em `a404079`: `isolated_dipole_<α>.dat`.)

v4 (29/12): escritas a §3.3 (tempo da magnetização), a referência do dipolo
isolado para M com Martsenyuk–Raikher–Shliomis (τ_⊥ bate com τ_M,iso a ~1 % para
α ≥ 3), o apêndice A (τ_iso com máximo em α ≈ 2,5; τ_M,iso), a §6.6 (campo:
fig. tau_alpha, modes_alpha, tabela tab_alpha) e a §6.9 (τ_M contra τ_Q′ nas três
varreduras, fig. magnetization). Resultado central: τ_M/τ_Q′ segue o dipolo
isolado (2,4 em α = 1 → 1,07 em α = 15); separação de escalas só contra τ_B e
τ_M,iso. O resumo do autor diz o contrário (estrutura "várias vezes" mais lenta
que a magnetização): avisar. Falta na v4: tabela de φ = 0,30 (nota vermelha na
§6.9) e teste do contato (§2.4); `data/` e figuras via `make_figures.py`.

Varredura em λ em φ = 0,30 com HI concluída (29/12 18h14) e analisada
(relaxação + magnetização); dados em `drafts/structure_time_article/data/`
(`*_lambda_B17_hi_phi030`). Na v4: tabela `tab:dense` (gerada por
`table_dense()` em `make_figures.py`, φ = 0,15 e 0,30, com λ = 3 das varreduras
em φ) e dois parágrafos no fim da §6.9 no lugar da nota vermelha. Resultado: em
φ = 0,30 os tempos crescem muito menos com λ (τ_Q′ = 0,62 em λ = 5 contra ≥ 1,59),
a ordem cresce com λ e todos os modos ficam mais rápidos; τ_M/τ_Q′ = 1,13 a 1,23;
τ_Q′/τ_B ≤ 0,94. Interpretação (campo local mais forte) apenas sugerida no texto.
Teste do contato iniciado em seguida (mole 18h17; duro depois), previsão de
término ~18 h de 30/12. Falta na v4: só o teste do contato (§2.4, tabela de
parâmetros, custo).

Teste do contato concluído (30/12 10h41, fila vazia; `run_all.sh` e `run.sh`
podem ser editados de novo) e analisado (relaxação + magnetização). Na v4: nova
§6.8 "Stiffness of the contact" (fig. `contact`, tabela `tab:contact`, geradas
por `contact()` e `table_contact()` em `make_figures.py`; sobreposições em
`data/contact_overlaps.dat`), ressalva da §2.4 reescrita, descrição das rodadas
na reprodutibilidade, custo, transiente e uma frase na §6.10. Resultado: sem efeito
até λ = 3,2; em λ ≥ 4,1 os tempos caem com o contato mais duro (λ = 5: 2,67 /
1,74 / 1,27); os pontos colapsam contra λ(1 + 3ε̄/2), ou seja, a referência
equivale a esferas rígidas com λ ~8 % maior. As sementes do estágio duro não são
as da referência (o `run_all.sh` numera pela posição na lista): comparação
estatística, não pareada. A v4 está completa do nosso lado; faltam resumo,
introdução e conclusões (autores), DOI e a frase do resumo sobre o tempo da
magnetização (avisado: a separação só existe contra τ_B e τ_M,iso).

Dedução detalhada do apêndice A (31/12), a pedido do autor, em
`v4/appendix_A_derivation.pdf` (números e figuras:
`scripts/isolated_dipole_derivation.py`). Recorrência independente e simulação de
Langevin confirmam os números do apêndice.

Quinta versão (31/12) em `drafts/structure_time_article/v5/`, com a revisão do autor na
v4 (`v4/v4_revised.pdf`, só no servidor): saíram as §3.8 e §6.8 e as tabelas de parâmetros
e do ajuste de τ(λ); §4 em texto corrido, com a rigidez do contato num parágrafo; χ²
definido (Eq. 35); n_c = número médio de vizinhos próximos; resultados na ordem das
figuras, com a nova Fig. 6 (|Q̄| e atraso contra λ e φ); tabela do espectro sem erros; a
tabela de τ(φ) virou a Fig. 12. Ajuste contra φ: A φ^b e^(−cφ) (χ² reduzido conjunto 1,1; a
exponencial, 1,7, é rejeitada, p = 0,003). Tempos exatos dos cinco modos do dipolo isolado
(α = 5): 0,160, 0,123, 0,123, 0,227, 0,230. Corrigidos no apêndice A: 0,535 em campo nulo e o
peso do autovalor −4,44. Figuras da v5 em `v5/figures/`; as da v4 ficam em `figures/`.
Em 01/01/2027, a pedido do autor, saiu a tabela da varredura em α (repetia as Figs. 14 e
16) e o resumo foi ajustado aos dados: a estrutura é várias vezes mais lenta que a
magnetização do dipolo isolado, não que a da suspensão, que relaxa junto com a estrutura.
O estudo da rigidez do contato pode virar
outro artigo (`make_figures.py --contact`).

Sexta versão (01/2027) em `drafts/structure_time_article/v6/`, com a revisão do autor na v5
(`v5/v5_revised.pdf`, só no servidor). A figura de τ(λ) saiu e τ_Q′ entrou na Tabela 2; faixas
das figuras ajustadas aos dados; leitura do χ² no texto. Sentido da constante c_∞: com
atrasos até 25 (`scripts/long_delays.py`, `data/long_delays.dat`) ela decai, em λ = 5, com um
tempo de 10 a 16, nos modos grau de ordem e diretor no plano; não é deriva comum às
realizações. HI: τ_Q′ 3 a 13% maior em 8 de 10 λ (média 5 ± 2% para λ ≤ 3,7) e maior nos seis φ.
À espera do autor: revisão da v6, introdução e conclusões.

Susceptibilidade complexa em campo oscilante concluída em 24/12
(`validation/complex_susceptibility`, formulação §8.3 e §9.2): λ = 0 bate com
Brown; λ = 1, φ = 0,05 bate com Berkov et al. (2009) até ωτ_B = 0,8 e fica
1 % a 5,5 % abaixo acima disso; HI sem efeito. Questão aberta: χ′ de λ = 0
~1 % acima de Brown em baixa frequência (causa não identificada).

Sedimentação livre longa (T = 600) concluída e incorporada (`51c9ab4`): painel
(d) da figura 5 com D_zz normalizado contra a/l e extrapolação 0,23 ± 0,05 contra
0,19 de Cunha et al. (2002). A rodada T = 300 está em
`validation/velocity_fluctuations/cases/settling_T300` (pode ser apagada).

## Flutuações de velocidade (22/12/2026)

- Bugs C1 a C8 corrigidos; estatísticas de simulações estáticas (`5b84038`);
  diagnóstico `density_fluctuation.plt` (`b2ed8fe`).
- Validação completa em `validation/velocity_fluctuations` e na seção 9.4 da
  formulação (`068d79f`, `627ccdf`): autodifusão, arranjos aleatórios contra
  Caflisch–Luke, partículas livres contra Cunha et al. (2002).
- Decisões do autor:
  1. precisão de `FT − F_browniana` no B17 (precisão simples, erro ~10⁻⁵);
  2. divisor N − 1 na variância instantânea (Cunha 2002, eq. 32); hoje é N;
  3. caixa alta (h/l = 3) para comparar diretamente com Cunha et al. (2002)
     (T = 600 já feito);
  4. [feito em 24/12] N = 500 sem HI em λ = 5.

## Outras tarefas, em ordem

### 1. F18, continuação de simulação

- Nomes de arquivos (`position*`, `velocity*`, `test_particle.plt`) e gravação
  de `shear_offset`. Teste: rodar direto e em duas partes.

### 2. F14 e F15

- Rampa de frequência do campo (fator 1/n_f e `intervalo`) e RK4 do Duffing.
  As duas mudam a física dessas opções: pedir aprovação. Depois, retirar os
  itens correspondentes de "Limits of the model" na formulação.

### 3. Decisões do autor

- F11 (polidispersidade), F17 (fator de estrutura) e St_r = 0,3 St na F10.

### 4. Estudos

- Campanha de ablação B0–B17 (`tests/ablation/`). Já se sabe que o contato
  muda a magnetização com λ = 4 e não muda com λ = 1 (ver handoff).
- Casos novos da Fase C: difusão livre, campo rotativo de partícula isolada e
  rotação em cisalhamento.

Depois: Fase E (HI rotacional).

## Regras

- Conversar em português; planejar e pedir aprovação antes de mudar física.
- Uma correção por commit, com `make test` verde; `make test-all` quando
  mexer nos kernels.
- Push em `dev-2026` autorizado pelo autor (16/12/2026) conforme os testes derem
  bons resultados, incluindo as tags.
