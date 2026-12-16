# Próxima sessão: rigidez do contato (F21) e continuação de simulação (F18)

Leia este arquivo inteiro e depois `docs/dev/SIMMSUS_2026_HANDOFF.md`, que tem
as convenções, o fluxo git e o roteiro completo. Ao fim da sessão, atualize o
handoff e substitua o conteúdo deste arquivo pelo plano da sessão seguinte.

## Contexto imediato

- Concluídas: F0, F8 a F10, F12, F13, F19, F20, F22 e F23 (tags até
  `ablation-B14`; a F23, Δt automático, não tem tag porque não muda a dinâmica
  com Δt dado).
- As somas de Ewald estão verificadas contra referências independentes em caixas
  cúbicas, alongadas e cisalhadas, nos modos SERIAL, OPENMP e OPENACC. Dipolos
  livres batem com Langevin e, em cisalhamento, com Fokker–Planck.
- `make test-all` passa no servidor com todos os compiladores.
- Limites conhecidos da HI: sem rotação, sem stresslets e com ruído Browniano
  que não satisfaz flutuação-dissipação (Fase E).
- O PDF da formulação está desatualizado: falta `algorithm.sty` no servidor
  (pacote `texlive-science`).

## Tarefas, em ordem

### 1. F21 [decisão], rigidez do contato

- O Hertz tem constante fixa (100). Com λ ≥ 5 ou Pe ≤ 0,1 as sobreposições são
  grandes (até 1,3 raios em cisalhamento com Pe = 0,1).
- Opção: constante escolhida pelas forças da simulação, para limitar a
  sobreposição esperada. `contact_overlap` (`time_step.f90`) já faz essa
  estimativa, e o Δt automático se ajusta sozinho.
- Muda a estrutura com λ alto: pedir aprovação, tag `ablation-B15`.

### 2. F18, continuação de simulação

- Nomes de arquivos (`position*`, `velocity*`, `test_particle.plt`) e gravação
  de `shear_offset`. Teste: rodar direto e em duas partes.

### 3. F14, F15 e F16

- Rampa de frequência, RK4 do Duffing e remoção inicial de sobreposição.

Depois: F11 e F17 (decisões do autor), campanha de ablação e validações da
Fase C com a B14 e Δt automático.

## Regras

- Conversar em português; planejar e pedir aprovação antes de mudar física.
- Uma correção por commit, com `make test` verde; `make test-all` quando
  mexer nos kernels.
- Push só quando o autor pedir, incluindo as tags (`git push --tags`).
