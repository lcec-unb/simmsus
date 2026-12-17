# Próxima sessão: varredura τ(λ) e ruído Browniano com HI

Leia este arquivo inteiro e depois `docs/dev/SIMMSUS_2026_HANDOFF.md`, que tem
as convenções, o fluxo git e o roteiro completo. Ao fim da sessão, atualize o
handoff e substitua o conteúdo deste arquivo pelo plano da sessão seguinte.

**Se as simulações pararam (queda de energia), comece por
`docs/dev/RESTART_PLAN.md`**: estado da fila, testes que faltam na B17 e
comandos para retomar.

## Contexto imediato

- Concluídas: F0, F8 a F10, F12, F13, F16 e F19 a F24 (tags até
  `ablation-B16`). As duas últimas tags: rigidez automática do contato (B15) e
  arranjo inicial aleatório sem sobreposições nem aglomerados (B16).
- As validações da magnetização e da sedimentação estão em `validation/`, com
  scripts e figuras. Os resultados estão no handoff, Fase C.
- README, `validation/`, `benchmarks_HPC/` e a formulação são textos para o
  usuário: não citar neles testes de desenvolvimento, tags ou correções.
- O PDF da formulação compila no servidor: `latexmk -pdf` em
  `docs/formulation/`.
- Resultados antigos com arranjo inicial aleatório partiam de aglomerados com
  sobreposição. Importa sobretudo para médias iniciais e simulações estáticas.
- Limites conhecidos da HI: sem rotação, sem stresslets e com ruído Browniano
  que não satisfaz flutuação-dissipação (Fase E).

## Prioridade do autor (16/12/2026)

1. Varredura em λ em `campaigns/tau_M_lambda_rotating/`, com HI
   (`sweep_lambda_B16_hi`) e sem HI (`sweep_lambda_B16_nohi`). Extrair com `analyze_relaxation.py` o tempo de
   estrutura e o espectro (1, 2, 3 exponenciais) e comparar com e sem HI.
   - C_Q no referencial fixo cruza zero por causa da rotação do campo; o
     tempo de estrutura deve sair do referencial girante.
   - Referência exata para λ → 0: `isolated_dipole` (Fokker–Planck).
2. Ruído Browniano com B·Bᵀ = M na presença de HI (Fase E do handoff). O autor
   concordou com o plano e pediu um esquema aproximado, mais barato que Cholesky.
   Proposta: montar M uma vez por passo, com as tabelas de Ewald atuais, e obter
   B·z por Lanczos. Protótipo em Python (φ = 0,15, N = 128 e 400): erro de 1 % com
   4 a 6 iterações e de 0,1 % com 7 a 10, inclusive em cadeias com sobreposição;
   em um núcleo, M·v custa 0,017 ms contra 1,7 ms do Cholesky (N = 128) e
   0,14 ms contra 20 ms (N = 400). Hoje a variância do ruído fica de 0,16 a 5
   vezes a correta (N = 128), conforme o modo.
   Testes: covariância = M; magnetização de equilíbrio em campo constante igual
   com e sem HI. Tag `ablation-B17` e formulação atualizada no mesmo passo.
3. Repetir a varredura com HI e o ruído corrigido, e comparar os três cenários,
   também por tipo de flutuação.
4. Varredura em φ com o modelo completo em λ = 3 (escolha do autor, para o
   acoplamento entre HI e dipolos ficar claro), com e sem HI, nas mesmas
   sementes. Depois, conferir o tamanho da caixa em λ = 5 com N = 500.

As etapas 1, 3 e 4 rodam em fila com `run_all.sh` (`start` e `status`).

Convenções reforçadas pelo autor: manter a arquitetura original do código e
atualizar `docs/formulation/` a cada mudança. O espectro de relaxação de Q é a
linha científica e, ao mesmo tempo, o guia das correções do código.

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

- Campanha de ablação B0–B16 (`tests/ablation/`). Já se sabe que o contato
  muda a magnetização com λ = 4 e não muda com λ = 1 (ver handoff).
- Varredura τ_M(λ) em `campaigns/tau_M_lambda_rotating/` com a B16.
- Casos novos da Fase C: difusão livre, campo rotativo de partícula isolada e
  rotação em cisalhamento.

Depois: Fase E (Browniano com HI e HI rotacional).

## Regras

- Conversar em português; planejar e pedir aprovação antes de mudar física.
- Uma correção por commit, com `make test` verde; `make test-all` quando
  mexer nos kernels.
- Push em `dev-2026` autorizado pelo autor (16/12/2026) conforme os testes derem
  bons resultados, incluindo as tags.
