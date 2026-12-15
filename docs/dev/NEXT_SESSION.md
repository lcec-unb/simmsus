# Próxima sessão: primeira sessão do Claude Code no servidor L2C

Prompt de partida da primeira sessão de desenvolvimento no servidor
(`/mnt/dados/simmsus`). Leia este arquivo inteiro e depois
`docs/dev/SIMMSUS_2026_HANDOFF.md`, que tem as convenções, o fluxo git e o
roteiro completo. Ao fim da sessão, atualize o handoff e substitua o conteúdo
deste arquivo pelo plano da sessão seguinte.

## Contexto imediato

- **Máquina:** servidor L2C, com GPU e nvfortran, clone em `/mnt/dados/simmsus`,
  branch `dev-2026`. O build `make openacc` compila.
- **Regressão:** `run_regression.sh --tol 1e-3` com o executável nvfortran
  **falhou em todos os arquivos**. O diagnóstico, ainda a confirmar, aponta
  infraestrutura e não física:
  1. `random_number` dá sequências diferentes no gfortran (que gerou as
     referências) e no nvfortran, mesmo com a mesma semente. As trajetórias
     divergem desde a posição inicial (`position 1.xyz`, linha 3).
  2. A saída livre `write(u,*)` do nvfortran quebra registros longos em duas
     linhas: `test_particle.plt` tem 21 linhas contra 11.
  3. Os casos de regressão usam `PARALLEL MODE = SERIAL` e não exercitam os
     kernels OpenACC.
- **Varredura τ_M(λ) antiga:** foi interrompida e arquivada fora do
  repositório. Só deve ser refeita depois da F8 (HI recíproco).

## Tarefas desta sessão, em ordem

### 1. Confirmar o diagnóstico, sem mudar código

```bash
cd /mnt/dados/simmsus && git switch dev-2026 && git pull --ff-only
cd src && make clean && make openacc

# (a) quebra de linha do nvfortran
mkdir -p /tmp/chk && cd /tmp/chk
cp /mnt/dados/simmsus/tests/regression/cases/brownian_dipolar/simconfig.dat .
/mnt/dados/simmsus/src/simmsus.ex > run.log 2>&1
head -4 test_particle.plt

# (b) unitários com nvfortran (não dependem da sequência aleatória)
cd /mnt/dados/simmsus/src
make unit-tests FC=nvfortran \
  FFLAGS='-O2 -acc -gpu=ccnative,mem:managed -Mfree -module build/mod -I build/mod'
```

O que esperar:
- (a) cada registro de `test_particle.plt` aparece dividido em duas linhas;
- (b) os cinco testes passam: `test_pbc`, `test_contact`,
  `test_dipolar_image`, `test_rng` e `test_prefactors`.

Se (b) falhar, isso é prioridade sobre todo o resto: indica diferença real
entre compiladores. Investigar antes de seguir.

### 2. Planejar a F0 e apresentar ao autor antes de implementar

A F0 torna a regressão portável entre compiladores e passa a testar a GPU:

1. **Gerador aleatório próprio** em `randomica` (`src/brownian.f90`):
   - por exemplo xoshiro128** ou splitmix64, em `integer(8)`;
   - sequência idêntica em gfortran, ifx e nvfortran;
   - manter a interface atual: semeado uma vez, a partir de `rng_seed` ou do
     relógio;
   - **decisão do autor:** muda as sequências, então exige regenerar as
     referências e criar a tag `ablation-B6`;
   - ajustar `test_rng`.
2. **Formatos explícitos** nas escritas de dados que hoje usam `write(u,*)`.
   Localizar com `grep -n "write(u_.*,\*)" src/*.f90`; `test_particle.plt` é um
   exemplo. Não mexer nas mensagens de tela.
3. **Casos de regressão OPENACC:** cópias dos três casos com
   `PARALLEL MODE = OPENACC`, comparadas com tolerância contra as referências
   SERIAL. Para isso, `run_regression.sh` precisa aceitar um modo de
   comparação entre os dois.
4. **Critério de aceitação:**
   - referências regeneradas com gfortran nesta máquina ou na pessoal;
   - o build nvfortran em modo SERIAL reproduz as referências com `--tol`;
   - o modo OPENACC reproduz com tolerância a definir, por exemplo `1e-3` nas
     primeiras saídas;
   - `make test` verde com gfortran.

Commits separados para 1, 2 e 3.

### 3. Depois da F0

Seguir o roteiro do handoff, começando pela **F8**: o termo recíproco
hidrodinâmico usa `kr` (k̂·r̂) no lugar de `kr2` (cos(k·r)). A F8 vem com um
teste novo, `test_hydro_ewald`, que verifica a invariância em ξ e compara a
rede cúbica com Hasimoto.

## Regras desta sessão

- Conversar em português; planejar e pedir aprovação antes de mudar física.
- Uma correção por commit, com `make test` verde.
- Push só quando o autor pedir.
- Ao terminar:
  - marcar os itens concluídos no handoff;
  - reescrever este arquivo com o plano da sessão seguinte;
  - commit e push.
