# Próxima sessão: cisalhamento (F9, F13) e passo de tempo (F21)

Leia este arquivo inteiro e depois `docs/dev/SIMMSUS_2026_HANDOFF.md`, que tem
as convenções, o fluxo git e o roteiro completo. Ao fim da sessão, atualize o
handoff e substitua o conteúdo deste arquivo pelo plano da sessão seguinte.

## Contexto imediato

- Concluídas: F0, F8, F19 e F20 (tags até `ablation-B9`).
- As somas de Ewald hidrodinâmicas e dipolares estão verificadas contra
  referências independentes em caixas cúbicas e alongadas, com e sem pares
  sobrepostos, nos modos SERIAL, OPENMP e OPENACC. **Exceção:** cisalhamento
  (a rede recíproca não é deformada).
- `make test-all` passa no servidor com todos os compiladores.
- O PDF da formulação está desatualizado: falta `algorithm.sty` no servidor
  (pacote `texlive-science`).

## Tarefas, em ordem

### 1. F9, vorticidade do cisalhamento

- Relaxar ω em direção a T + ½∇×u∞, em vez de somar −γ̇/2 a cada passo. O mesmo
  para u_y += γ̇z no caminho com inércia.
- Teste: esfera livre gira com ω = −γ̇/2 (hoje ≈ 10,5 vezes mais).

### 2. F13, Lees–Edwards

- Usar a deformação acumulada ∫γ̇dt, reduzida módulo L.
- Deformar também a rede recíproca com a mesma deformação. Sem isso as somas
  de Ewald não são consistentes sob cisalhamento.
- Teste: invariância em ξ e comparação com somas convergidas em rede deformada.

### 3. F12, força de Ewald com um passo de atraso

- Calcular as forças periódicas antes de `sum_forces`.

### 4. F21 [decisão], passo de tempo com λ alto

- Medir a convergência em Δt de M e do número de contatos para λ = 1, 3 e 5 e
  propor um critério ao autor.

Depois: F18 (continuação de simulação), F10 e F11 (decisões do autor), antes
das validações da Fase C.

## Regras

- Conversar em português; planejar e pedir aprovação antes de mudar física.
- Uma correção por commit, com `make test` verde; `make test-all` quando
  mexer nos kernels.
- Push só quando o autor pedir, incluindo as tags (`git push --tags`).
