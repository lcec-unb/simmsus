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
outros modos concordam a ~1,5σ. Proposta ao autor (não iniciada): N = 500 sem HI
em λ = 5, para confirmar o efeito da HI no diretor fora do plano.

Sedimentação livre longa (T = 600, pedido do autor em 22/12) rodando em
`validation/velocity_fluctuations/cases/settling` (a de T = 300 está em
`cases/settling_T300`). Ao terminar: `postprocess.sh` já gera
`settling_dispersion.png` (D_zz contra l/a, com o ajuste de Cunha et al. 2002);
a figura 5 da formulação (`fig:settling`) passa a 2×2 com esse painel, e os
números da §9.3 e do README da validação devem ser atualizados. `run.sh`,
`plot_settling.gnu` e o README já foram alterados para T = 600, sem commit.

## Flutuações de velocidade (22/12/2026)

- Bugs C1 a C8 corrigidos; estatísticas de simulações estáticas (`5b84038`);
  diagnóstico `density_fluctuation.plt` (`b2ed8fe`).
- Validação completa em `validation/velocity_fluctuations` e na seção 9.3 da
  formulação (`068d79f`, `627ccdf`): autodifusão, arranjos aleatórios contra
  Caflisch–Luke, partículas livres contra Cunha et al. (2002).
- Decisões do autor:
  1. precisão de `FT − F_browniana` no B17 (precisão simples, erro ~10⁻⁵);
  2. divisor N − 1 na variância instantânea (Cunha 2002, eq. 32); hoje é N;
  3. se vale rodar a sedimentação livre mais longa (T = 600) para medir T_z,
     que hoje é só limite inferior (R_z = 0,16 no maior atraso), ou com caixa
     alta (h/l = 3) para comparar diretamente com Cunha et al. (2002).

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
