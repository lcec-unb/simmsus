# SIMMSUS 2026: handoff para continuidade do desenvolvimento

Este documento é o ponto de partida de qualquer sessão de desenvolvimento do
SIMMSUS 2026, em especial de sessões do Claude Code no servidor da L2C. Ele
registra o estado do código, as convenções de trabalho, o fluxo git e o
roteiro. **Mantenha-o atualizado ao fim de cada etapa** (seção "Estado atual"
e checklist do roteiro).

---

## 1. Objetivo

Produzir a versão 2026 do SIMMSUS com:

1. todos os bugs dos mecanismos físicos atuais corrigidos, um a um, com teste
   e ablação;
2. código organizado e documentado (README e `docs/formulation/`);
3. pasta `validation/` corrigida e validações refeitas com a versão corrigida;
4. depois disso, e somente sobre essa base estável, as novas implementações:
   - ruído Browniano consistente com o teorema de flutuação-dissipação na
     presença de interações hidrodinâmicas (B·Bᵀ = M);
   - interações hidrodinâmicas de rotação (acoplamentos translação–rotação e
     rotação–rotação no tensor de mobilidade, com somas de Ewald);
   - outras ideias do autor (markdown a ser fornecido).

---

## 2. Convenções de trabalho (preferências do autor)

- Comunicação em **português**; código, comentários e documentos científicos
  em inglês.
- **Planejar antes de implementar.** Apresentar o plano e esperar aprovação
  para qualquer mudança de física.
- **Mudanças mínimas e aditivas** sobre o código consolidado. Não renomear
  variáveis físicas nem alterar o formato do `simconfig.dat`; apenas linhas
  opcionais no fim, lidas com `iostat`. Manter o layout `(rea,N,3)`.
- **Uma correção por commit**, cada uma com:
  - teste unitário que falha antes e passa depois;
  - `make test` verde;
  - referências de regressão regeneradas **só** quando a física mudou de
    propósito (`run_regression.sh --update`);
  - tag `ablation-Bn` quando a correção altera a dinâmica.
- Decisões que mudam resultados publicados são do autor: perguntar antes.
- **Commit** a cada etapa concluída. **Push só quando o autor pedir.**
- Produção e validações longas rodam na GPU (`make openacc`). Configurações e
  scripts devem ser testados antes com versões reduzidas em SERIAL.

---

## 3. Máquinas e fluxo git

| Máquina | Papel |
|---|---|
| **Servidor L2C** (GPU, nvfortran) | desenvolvimento principal, commits e push, produção e validações |
| **Máquina pessoal** (gfortran) | `git pull`, testes locais, leitura e revisão |
| **GitHub** `lcec-unb/simmsus` | fonte única da verdade |

### Branches

| Branch | Uso |
|---|---|
| `main` | versão estável publicada; só recebe o merge final do 2026 |
| `dev-2026` | integração do SIMMSUS 2026; correções entram aqui, uma por commit |
| `feat/<nome>` | apenas para as implementações grandes (FDT com HI, HI rotacional); saem de `dev-2026` e voltam por merge |

Os artefatos de simulação (pastas `sweep_lambda_*`, `phi_*`, `runs/`, `build/`)
não são versionados (ver `.gitignore`). Resultados que precisam ser guardados
vão para um diretório fora do repositório, por exemplo `~/simmsus_runs/`.

### Rotina no servidor

```bash
cd ~/simmsus                          # ajuste ao caminho real
git switch dev-2026
git pull --ff-only                    # sempre antes de começar
# ... trabalho, testes ...
git add -p && git commit              # uma correção por commit
git push                              # quando o autor pedir
```

### Rotina na máquina pessoal

```bash
git switch dev-2026
git pull --ff-only                    # nunca editar sem antes puxar
cd src && make clean && make gfortran && make test
```

Se algo for editado na máquina pessoal: commitar, fazer `git push` e, no
servidor, `git pull --ff-only` antes de continuar. **Nunca** editar o mesmo
branch nas duas máquinas ao mesmo tempo. Com o `--ff-only`, uma divergência
aparece como erro em vez de merge silencioso.

---

## 4. Estado atual do código (dezembro de 2026)

Branch `dev-2026`, criado a partir de `refactor/limpeza-correcoes`.

### Correções já feitas (tags de ablação)

| Tag | Correção |
|---|---|
| `ablation-B0` | código original + semente opcional (`RANDOM SEED`) + diagnósticos + testes |
| `ablation-B1` | contorno periódico: partícula que sai pela face 0 reaparece na face oposta |
| `ablation-B2` | repulsão e contato de Hertz somados sobre todos os pares, com imagem mínima |
| `ablation-B3` | imagem mínima nas interações dipolares diretas |
| `ablation-B4` | gerador aleatório semeado uma única vez |
| `ablation-B5` | convenção padrão de λ (`dipolar_prefactors`) e somas de Ewald recíprocas magnéticas corrigidas |
| `ablation-B6` | gerador aleatório próprio (xoshiro128**), igual em todos os compiladores |
| `ablation-B7` | soma recíproca das interações hidrodinâmicas com cos(k·r) |
| `ablation-B8` | tensor de Rotne–Prager para pares sobrepostos na HI |
| `ablation-B9` | força e torque dipolares saturados no contato (r = 2) para pares sobrepostos |
| `ablation-B10` | cisalhamento: ω e velocidade com inércia relaxam para o escoamento local |
| `ablation-B11` | Lees–Edwards completo: deformação acumulada, redes real e recíproca inclinadas, salto nas faces em z |
| `ablation-B12` | forças dipolares de Ewald calculadas antes da soma de forças |
| `ablation-B13` | rotação exata dos dipolos |
| `ablation-B14` | sem relaxação rotacional quando não há inércia de partícula |

Também foram feitos, sem tag por não alterarem a dinâmica:
- `private` corretos nos laços OpenMP;
- autocorrelação de velocidade como média de ensemble;
- arrays alocados zerados;
- reorganização em módulos temáticos, livro-caixa de forças e torques com
  slots nomeados e unidades de arquivo nomeadas;
- formatos explícitos em todos os arquivos de dados;
- vetores recíprocos e ξ adequados a caixas alongadas (`ewald_parameters`).
  Caixas cúbicas não mudam;
- tabela `cof5` preenchida também quando só as forças dipolares são periódicas
  (antes as forças eram NaN com `PERIODIC MAGNETIC TORQUES = F`);
- passo de tempo automático com `NUMERICAL TIME-STEP = 0` (`time_step.f90`).

### Fatos técnicos estabelecidos

- **λ:** λ = μ₀m²/(4πd³kT), com d = 2a. Os pré-fatores são força = 24λ/Pe* e
  torque = 6λ/Pe*, com Pe* = Pe com sedimentação ou cisalhamento e Pe* = 1 na
  escala a²/D. Execuções anteriores a dezembro de 2026 tinham torques de Ewald
  ≈ π·λ e forças diretas λ/4.
- **Validação dipolar:** pós-correção (B5), M/Md bate com a MMF2 de Ivanov e
  Kuznetsova para λ = 1 (λ efetivo de 0,96 a 1,04). Refazer com a B14: o viés de
  2 % em λ = 0 (M/Md = 0,307 contra 0,313) vinha da atualização do dipolo (B13).
- **Dipolos livres:** com campo, M bate com Langevin (0,5374 ± 0,0013 contra
  0,5373, α = 2). Com campo e cisalhamento, M_y e M_z batem com a solução de
  Fokker–Planck das orientações.
- **HI periódica:** até a B6 a soma recíproca era nula (fator ímpar em k).
  Desde a B7 reproduz a rede cúbica exata (erro de 3·10⁻⁵ a 4·10⁻⁴) e somas
  convergidas independentes (10⁻⁵). Toda execução anterior com HI periódica
  precisa ser refeita.
- **Caos e compiladores:** SERIAL, OPENMP e OPENACC coincidem em ~10⁻⁶ por
  avaliação, mas os contatos amplificam o arredondamento. Trajetórias longas
  só podem ser comparadas estatisticamente.
- **Cisalhamento:** as somas de Ewald em rede inclinada batem com somas
  convergidas (erro < 10⁻⁴) nos três modos. A HI não inclui os stresslets. Toda
  execução anterior com cisalhamento precisa ser refeita.
- **Convergência em Δt** (B12, forças e torques de Ewald, φ = 0,15, N = 256,
  20 realizações, t = 10, α = 1). Vizinhos em contato por partícula / M_z
  (erro de M_z: 0,004 a 0,006 com λ ≤ 3 e até 0,014 com λ = 5):

  | Δt | λ = 1 | λ = 3 | λ = 5 |
  |---|---|---|---|
  | 0,01 | 0,39 / 0,402 | 0,86 / 0,576 | 1,26 / 0,696 |
  | 0,005 | 0,44 / 0,397 | 1,19 / 0,601 | 2,03 / 0,707 |
  | 0,002 | 0,47 / 0,403 | 1,34 / 0,613 | 2,18 / 0,705 |
  | 0,001 | 0,48 / 0,416 | 1,36 / 0,618 | 2,22 / 0,688 |
  | 0,0005 | — | 1,39 / 0,628 | 2,22 / 0,698 |

  Com Δt = 0,002 os contatos ficam a menos de 4 % do valor convergido. Com
  Δt = 0,01 e λ = 5 a sobreposição máxima chega a 1,8 raios, contra 0,7 com Δt
  pequeno.
- **Δt automático** (B14, 12 configurações, N = 128): magnetização e velocidade
  iguais às de Δt/4 dentro do erro; contatos a menos de 5 % (7 % em
  sedimentação). Com 4 Δt, os contatos ficam de 12 a 17 % baixos. O limite usual
  é o contato: Δt ≈ 0,0015 para Pe* = 1.
- **Contato mole.** O Hertz (100 ε^1,5) equilibra a atração dipolar no contato,
  3λ/Pe*, com sobreposição de 0,10 (λ = 1) a 0,28 (λ = 5) raios. Em
  cisalhamento com Pe = 0,1 a sobreposição chega a 1,3 raios. O código avisa
  quando a sobreposição esperada passa de 0,5.
- **Custo:** as forças dipolares diretas rodam em um só núcleo da CPU, mesmo no
  modo OPENACC, e dominam o tempo quando `PERIODIC MAGNETIC FORCES = F`.
- **Soma direta:** por imagem mínima, não reproduz a magnetização de volume,
  porque falta o campo de reação. Use torques de Ewald.
- **Descrição matemática completa:** `docs/formulation/simmsus_formulation.tex`,
  com PDF ao lado. A seção 9 lista os problemas em aberto.

### Testes

```bash
cd src
make gfortran && make test   # unitários + regressão (SERIAL, bit a bit)
make test-ifx                # ifx, com tolerância
make test-openmp             # modo OPENMP
make test-openacc            # nvfortran: unitários + SERIAL e OPENACC na GPU
make test-all                # tudo (recompila a cada alvo)
```

Rode `make test-all` no servidor antes de cada commit que mexa nos kernels.

Testes unitários, em `tests/unit/`: `test_pbc`, `test_contact`,
`test_dipolar_image`, `test_dipolar_contact` (pares sobrepostos),
`test_elongated_box` (caixas alongadas, nos três modos), `test_rng`,
`test_prefactors` (caminhos direto, Ewald e analítico), `test_parallel_modes` (SERIAL = OPENMP = OPENACC em uma avaliação
de HI, forças e torques), `test_hydro_ewald` (Hasimoto, par convergido,
invariância em ξ, simetria e pares sobrepostos), `test_shear_flow` (esfera livre
em cisalhamento, rotina `main` completa), `test_lees_edwards` (redes inclinadas,
faces em z e trajetória de um par), `test_force_order` (velocidade de cada
passo com as forças do mesmo passo), `test_free_dipoles` (Langevin),
`test_dipoles_in_shear` (Fokker–Planck) e `test_time_step` (Δt automático). A regressão tem quatro casos;
`shear_ewald` cobre cisalhamento, HI e forças de Ewald juntos.

A comparação com tolerância da regressão é frouxa: não detecta um erro de 1 %
no torque da GPU. Quem detecta é `test_parallel_modes`.

A ablação está em `tests/ablation/`. Os comandos estão no README da pasta; os
executáveis B0–B14 são compilados a partir das tags.

### Pendências na GPU (ainda não executadas)

- [x] `make openacc` do branch atual: compila no servidor (dezembro de 2026)
- [x] regressão com `--tol` no build nvfortran, em SERIAL e OPENACC (F0)
- [ ] campanha de ablação B0–B14 (e as próximas tags)
- [ ] validação dipolar completa com o código corrigido
- [ ] varredura τ_M(λ) em `campaigns/tau_M_lambda_rotating/`, a refazer:
      usar a B14 e o Δt automático; com λ ≥ 5, decidir antes o F21

---

## 5. Roteiro

### Fase A: correções dos mecanismos atuais

Origem: `docs/formulation`, seção 9. Cada item vira um commit (e uma tag de
ablação, se mudar a dinâmica). Os itens marcados **[decisão]** exigem que o
autor escolha o modelo antes da implementação.

- [x] **F0, regressão portável entre compiladores:** formatos explícitos,
      xoshiro128** em `randomica` (B6), `run_regression.sh --mode`,
      `test_parallel_modes` e alvos `make test-*`.
- [x] **F8, HI recíproco** (B7), com `test_hydro_ewald`.
- [x] **F19, pares sobrepostos:** Rotne–Prager na HI (B8) e dipolos saturados em
      r = 2 (B9), nos caminhos direto e de Ewald (`overlap_table`).
- [x] **F20, caixas alongadas** (`ewald_parameters`, `test_elongated_box`).
- [x] **F22, rotação exata do dipolo** (B13), com `test_free_dipoles`.
- [x] **F23, passo de tempo automático** (sugestão do autor):
      `NUMERICAL TIME-STEP = 0`, com `test_time_step`. Um mecanismo novo entra
      como um limite novo em `time_step_limits`. Não considera polidispersidade
      (depende da F11).
- [ ] **F21 [decisão], rigidez do contato.** A parte do passo de tempo está
      resolvida pela F23. Falta decidir a constante do Hertz (hoje 100, fixa): com
      λ ≥ 5 ou Pe ≤ 0,1 as sobreposições são grandes. Opção: constante
      proporcional às forças, para limitar a sobreposição esperada (por exemplo,
      0,1 raio), ao custo de Δt menor.
- [ ] **F18, continuação de simulação.** `setup.f90` lê `posicao*.plt`,
      `velocidade*.plt` e `particula_teste.plt`, mas o código grava
      `position*`, `velocity*` e `test_particle.plt` (visto por leitura, não
      executado). Com cisalhamento, a continuação também precisa gravar e ler
      `shear_offset`.
- [x] **F9, escoamento acumulado em ω e em u** (B10), com `test_shear_flow`.
- [x] **F10, relaxação rotacional** (B14): sem inércia de partícula, ω = T +
      ½∇×u∞, com `test_dipoles_in_shear`. Com `PARTICLE INERTIA = T` continua
      St_r = 0,1 fixo; para uma esfera homogênea seria 0,3 St **[decisão]**.
- [ ] **F11 [decisão], polidispersidade:**
  - β é relativo à partícula 1, que é sorteada;
  - a sedimentação escala com β³ e o Browniano com β⁻²;
  - o correto, com mobilidade 1/β, seria β² e β⁻¹ᐟ²;
  - definir também a escala de referência (raio médio?).
- [x] **F12, força dipolar de Ewald com um passo de atraso** (B12), com
      `test_force_order`. Os torques diretos ainda usam X^{n+1} e os de Ewald,
      X^n (diferença O(Δt)).
- [x] **F13, Lees–Edwards** (B11), com `test_lees_edwards`.
- [ ] **F14, rampa de frequência do campo.** Falta o fator 1/n_f; além disso,
      `intervalo` não é definido quando só a rampa de cisalhamento está ligada.
- [ ] **F15, Duffing.** Corrigir o RK4 dos estágios de h.
- [ ] **F16, remoção inicial de sobreposição.** Usar imagem mínima e repetir
      até não haver mais sobreposição.
- [ ] **F17 [decisão], fator de estrutura.** A opção só abre o arquivo: remover
      ou implementar S(k).
- [x] Remover o `__pycache__` versionado e revisar o `.gitignore`.

### Fase B: GPU e ablação

- [ ] `make openacc` e regressão com `--tol` a cada marco
- [ ] campanha de ablação com todas as tags, para testar a hipótese de que a
      estatística filtra as correções em propriedades médias Brownianas

### Fase C: validações (pasta `validation/` corrigida)

- [ ] **Dipolar:** M(φ) contra Langevin, MMF1 e MMF2 (`literature_database.py`);
      documentar o viés de dt.
- [ ] **Hidrodinâmica:**
  - separar o caso de rede cúbica (Hasimoto, exato) do caso aleatório
    (Batchelor, Richardson–Zaki, Brady–Durlofsky);
  - revisar o `literature_database.dat` e o README;
  - discutir o efeito de N finito.
- [ ] **Casos novos sugeridos:**
  - difusão translacional e rotacional livre (D* = 1/Pe*, D_r* = 3/(4Pe*));
  - campo rotativo de partícula isolada (frequência crítica);
  - cisalhamento: rotação de Jeffery de esfera, ω = −γ̇/2.
- [ ] Atualizar o README de cada pasta e o README principal.

### Fase D: documentação e versão

- [ ] Atualizar `docs/formulation/simmsus_formulation.tex` após cada correção;
      a seção 9 vira um histórico de correções.
- [ ] Merge `dev-2026` → `main` e tag `v2026.0`.

### Fase E: novas implementações (cada uma em `feat/<nome>`)

- [ ] **Browniano consistente com flutuação-dissipação com HI.** Gerar o ruído
      B·Ψ com B·Bᵀ = M (Cholesky para N pequeno; Lanczos ou Chebyshev de Fixman
      para N grande). Validar pela difusão de pares e pela distribuição de
      equilíbrio.
- [ ] **HI rotacional.** Mobilidade grande M_UF, M_UL, M_ΩF, M_ΩL (RPY),
      periódica por Ewald. Torques passam a gerar translação e
      vice-versa. Validar contra soluções exatas de duas esferas e contra
      resultados de rede.
- [ ] Ideias adicionais do autor (markdown a ser fornecido).

---

## 6. Como retomar uma sessão (Claude Code no servidor)

1. `git switch dev-2026 && git pull --ff-only`
2. Ler este arquivo e a seção 9 de `docs/formulation/simmsus_formulation.tex`.
3. Ver o último item marcado no roteiro e o `git log --oneline -15`.
4. Propor o plano do próximo item ao autor, em português, antes de editar o
   código.
