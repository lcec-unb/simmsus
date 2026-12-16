# Próxima sessão: continuação de simulação (F18), F14 e F15

Leia este arquivo inteiro e depois `docs/dev/SIMMSUS_2026_HANDOFF.md`, que tem
as convenções, o fluxo git e o roteiro completo. Ao fim da sessão, atualize o
handoff e substitua o conteúdo deste arquivo pelo plano da sessão seguinte.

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

## Tarefas, em ordem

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
- Push só quando o autor pedir, incluindo as tags.
