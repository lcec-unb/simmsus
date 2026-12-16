# Próxima sessão: pares sobrepostos (F19) e caixas alongadas (F20)

Leia este arquivo inteiro e depois `docs/dev/SIMMSUS_2026_HANDOFF.md`, que tem
as convenções, o fluxo git e o roteiro completo. Ao fim da sessão, atualize o
handoff e substitua o conteúdo deste arquivo pelo plano da sessão seguinte.

## Contexto imediato

- F0 e F8 estão concluídas (tags `ablation-B6` e `ablation-B7`).
- `make test-all` passa no servidor com gfortran, ifx, OpenMP e nvfortran
  (SERIAL e OPENACC na GPU).
- Em caixa cúbica e sem sobreposições, as somas de Ewald hidrodinâmicas e
  dipolares estão verificadas contra referências independentes.
- O PDF da formulação está desatualizado: falta `algorithm.sty` no servidor
  (pacote `texlive-science`). Recompilar na máquina pessoal ou instalar.

## Tarefas, em ordem

### 1. F19 [decisão], pares sobrepostos

- **HI:** para r < 2, acrescentar à parte real a diferença entre o tensor RPY
  de sobreposição, (1 − 9r/32) I + (3r/32) r̂r̂, e a forma de campo distante.
- **Dipolos:** decisão do autor. Opções:
  1. manter a interação de dipolos pontuais com r saturado em 2 (contínua);
  2. desligar a interação por completo, removendo também o resto recíproco;
  3. manter como está.
- **Teste:** varredura em r através de r = 2, com continuidade e invariância
  em ξ; autovalores da mobilidade positivos com sobreposições.
- Mesma regra nos caminhos direto e de Ewald.

### 2. F20, caixas alongadas

- Escolher ξ pelo menor lado e estender n_z até a razão de aspecto;
  dimensionar os arrays recíprocos por `nbr` em vez de 27.
- Teste: caixa 12 × 12 × 24 contra somas convergidas.
- Com razão 1 o resultado não pode mudar (referências bit a bit).

### 3. Depois

F9 (vorticidade), F12 (atraso da força de Ewald), F13 (Lees–Edwards) e F18
(continuação), antes das validações da Fase C.

## Regras

- Conversar em português; planejar e pedir aprovação antes de mudar física.
- Uma correção por commit, com `make test` verde; `make test-all` quando
  mexer nos kernels.
- Push só quando o autor pedir, incluindo as tags (`git push --tags`).
