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

Também foram feitos, sem tag por não alterarem a dinâmica:
- `private` corretos nos laços OpenMP;
- autocorrelação de velocidade como média de ensemble;
- arrays alocados zerados;
- reorganização em módulos temáticos, livro-caixa de forças e torques com
  slots nomeados e unidades de arquivo nomeadas.

### Fatos técnicos estabelecidos

- **λ:** λ = μ₀m²/(4πd³kT), com d = 2a. Os pré-fatores são força = 24λ/Pe* e
  torque = 6λ/Pe*, com Pe* = Pe com sedimentação ou cisalhamento e Pe* = 1 na
  escala a²/D. Execuções anteriores a dezembro de 2026 tinham torques de Ewald
  ≈ π·λ e forças diretas λ/4.
- **Validação dipolar:** pós-correção, M/Md bate com a MMF2 de Ivanov e
  Kuznetsova para λ = 1 (λ efetivo de 0,96 a 1,04). Há um viés de integração em
  λ = 0 com dt = 0,01: M/Md = 0,307, contra 0,313 de Langevin.
- **Soma direta:** por imagem mínima, não reproduz a magnetização de volume,
  porque falta o campo de reação. Use torques de Ewald.
- **Descrição matemática completa:** `docs/formulation/simmsus_formulation.tex`,
  com PDF ao lado. A seção 9 lista os problemas em aberto.

### Testes

```bash
cd src
make gfortran && make test            # unitários + regressão (SERIAL, bit a bit)
make openacc                          # na GPU
../tests/regression/run_regression.sh --tol 1e-3   # regressão em OPENACC
```

Testes unitários existentes, em `tests/unit/`: `test_pbc`, `test_contact`,
`test_dipolar_image`, `test_rng` e `test_prefactors`. Este último compara os
caminhos direto, Ewald e analítico, verifica a invariância em ξ e confere com
uma referência em Python.

A ablação está em `tests/ablation/`. Os comandos estão no README da pasta; os
executáveis B0–B5 são compilados a partir das tags.

### Pendências na GPU (ainda não executadas)

- [x] `make openacc` do branch atual: compila no servidor (dezembro de 2026)
- [ ] regressão com `--tol` no build nvfortran: **falha por motivos de
      infraestrutura, não de física** (ver F0 no roteiro):
  - `random_number` gera sequências diferentes em gfortran e nvfortran, mesmo
    com a mesma semente; as trajetórias divergem desde a posição inicial;
  - a saída livre (`write(u,*)`) do nvfortran quebra registros longos em duas
    linhas (`test_particle.plt` com 21 linhas contra 11);
  - os casos de regressão usam `PARALLEL MODE = SERIAL` e por isso não
    exercitam os kernels OpenACC.
- [ ] campanha de ablação B0–B5 (e as próximas tags)
- [ ] validação dipolar completa com o código corrigido
- [ ] varredura τ_M(λ) em `campaigns/tau_M_lambda_rotating/`, a refazer
      **depois** da correção F8 (a configuração usa HI)

---

## 5. Roteiro

### Fase A: correções dos mecanismos atuais

Origem: `docs/formulation`, seção 9. Cada item vira um commit (e uma tag de
ablação, se mudar a dinâmica). Os itens marcados **[decisão]** exigem que o
autor escolha o modelo antes da implementação.

- [ ] **F0 [decisão], regressão portável entre compiladores** (fazer antes de
      F8):
  - gerador aleatório próprio dentro de `randomica` (por exemplo
    xoshiro128** ou splitmix64, em inteiros de 64 bits), com sequência
    idêntica em gfortran, ifx e nvfortran. Muda as sequências, e portanto
    exige regenerar as referências e nova tag de ablação;
  - formatos explícitos em todas as escritas `write(u,*)` de dados (por
    exemplo `test_particle.plt`, `vel_tempo.plt`);
  - casos de regressão OPENACC (mesmas configurações com
    `PARALLEL MODE = OPENACC`), comparados com tolerância contra as
    referências SERIAL;
  - unitários também com nvfortran: `make unit-tests FC=nvfortran
    FFLAGS='<flags do alvo openacc>'`.
- [ ] **F8, HI recíproco** (`periodic_interactions.f90`,
      `periodic_hydrodynamic_reciprocal`). O termo usa `kr` = k̂·r̂ no lugar de
      `kr2` = cos(k·r), e com isso o termo próprio (j = i) some.
  - Evidência: as velocidades variam até 32 % com ξ; com cos(k·r), a variação
    é de 2·10⁻⁴.
  - Efeito na sedimentação de suspensão aleatória: velocidade 10–15 % menor,
    de 0,580 para 0,677 em φ = 0,05. A rede cúbica fica inalterada (Hasimoto).
  - Teste novo: `test_hydro_ewald`, com invariância em ξ para N aleatório e
    forças aleatórias, mais a rede cúbica contra Hasimoto.
- [ ] **F9, vorticidade do cisalhamento acumulada.** Em `main.f90`, ω_x −= γ̇/2
      após `resomega`, sobre um ω que persiste entre passos. O estacionário fica
      ≈ 10,5 × (−γ̇/2) com dt = 0,01. Correção: relaxar em direção a
      T + ½∇×u∞. O mesmo acúmulo acontece com u_y += γ̇z no caminho com inércia
      (T2).
- [ ] **F10 [decisão], relaxação rotacional sempre ativa** (Str = 0,1 fixo,
      mesmo com `PARTICLE INERTIA = F`). Opções:
  - ω = T sem inércia;
  - Str como entrada opcional.
- [ ] **F11 [decisão], polidispersidade:**
  - β é relativo à partícula 1, que é sorteada;
  - a sedimentação escala com β³ e o Browniano com β⁻²;
  - o correto, com mobilidade 1/β, seria β² e β⁻¹ᐟ²;
  - definir também a escala de referência (raio médio?).
- [ ] **F12, força dipolar de Ewald com um passo de atraso.** O
      `sum_forces` roda antes de `periodic_interactions`. Os torques diretos
      usam X^{n+1} e os de Ewald usam X^n.
- [ ] **F13, Lees–Edwards.** Usar a deformação acumulada ∫γ̇dt (essencial em
      cisalhamento oscilatório) e reduzi-la módulo L.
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
