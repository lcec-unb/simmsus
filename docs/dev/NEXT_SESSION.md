# Próxima sessão: rotação do dipolo (F22), relaxação rotacional (F10) e Δt (F21)

Leia este arquivo inteiro e depois `docs/dev/SIMMSUS_2026_HANDOFF.md`, que tem
as convenções, o fluxo git e o roteiro completo. Ao fim da sessão, atualize o
handoff e substitua o conteúdo deste arquivo pelo plano da sessão seguinte.

## Contexto imediato

- Concluídas: F0, F8, F9, F12, F13, F19 e F20 (tags até `ablation-B12`).
- As somas de Ewald hidrodinâmicas e dipolares estão verificadas contra
  referências independentes em caixas cúbicas, alongadas e cisalhadas, com e sem
  pares sobrepostos, nos modos SERIAL, OPENMP e OPENACC.
- `make test-all` passa no servidor com todos os compiladores.
- Limites conhecidos da HI: sem rotação, sem stresslets e com ruído Browniano
  que não satisfaz flutuação-dissipação (Fase E).
- O PDF da formulação está desatualizado: falta `algorithm.sty` no servidor
  (pacote `texlive-science`).

## Tarefas, em ordem (todas dependem de aprovação do autor)

### 1. F22, rotação do dipolo

- Trocar a atualização componente a componente (`evoldip`) pela rotação exata de
  ângulo |ω|Δt em torno de ω.
- Teste: dipolos livres em campo fraco, M contra Langevin (hoje 2 % abaixo com
  St_r = 0,1 e 35 % abaixo com St_r = 0).
- Muda todas as execuções com dipolos: tag `ablation-B13` e novas referências.

### 2. F10 [decisão], relaxação rotacional com St_r = 0,1 fixo

- Opções: ω = T sem inércia de partícula, ou St_r como entrada opcional.
- Só depois da F22: com o `evoldip` atual, St_r = 0 piora o resultado.
- Teste: resposta linear sob cisalhamento, M_y e M_z em função de γ̇.

### 3. F21 [decisão], passo de tempo e rigidez do contato

- A tabela de convergência está no handoff ("Fatos técnicos").
- Proposta: Δt ≤ 0,002 para λ ≥ 3 ou quando a estrutura importa. Repetir a tabela
  depois da F22 e da F10.

### 4. F18, continuação de simulação

- Nomes de arquivos e gravação de `shear_offset`.

Depois: F11, F14 a F17, campanha de ablação e validações da Fase C.

## Regras

- Conversar em português; planejar e pedir aprovação antes de mudar física.
- Uma correção por commit, com `make test` verde; `make test-all` quando
  mexer nos kernels.
- Push só quando o autor pedir, incluindo as tags (`git push --tags`).
