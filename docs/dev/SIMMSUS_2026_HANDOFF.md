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
- **Commit** a cada etapa concluída. **Push** em `dev-2026`, com as tags, autorizado
  pelo autor (16/12/2026) conforme os testes derem bons resultados; nos demais
  branches, só quando o autor pedir.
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
| `ablation-B15` | constante do contato de Hertz calculada pelas forças (sobreposição esperada de 0,1 raio) |
| `ablation-B16` | arranjo inicial aleatório sem sobreposição e em equilíbrio de esferas rígidas |
| `ablation-B17` | ruído Browniano com interações hidrodinâmicas satisfaz flutuação-dissipação (M^½ por Lanczos) |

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
- passo de tempo automático com `NUMERICAL TIME-STEP = 0` (`time_step.f90`);
- arranjo inicial ordenado para qualquer N. Com N = 125 ou N ≥ 216 várias
  partículas caíam no mesmo ponto.
- **estatísticas de velocidade refeitas** (21/12/2026, commits `ab2bbd7` a
  `c26f5af`, seção 8.2 da formulação). Elas mudam só o que é gravado e analisado,
  não a dinâmica:
  - velocidade gravada (`UR`) sem a parte browniana e sem o escoamento imposto,
    montada a partir das forças e não por subtração; com inércia, a velocidade
    inteira;
  - deslocamento acumulado a cada passo (`SD`, `displacement<j>.plt`) e
    dispersão de Einstein (`dispersion.plt`);
  - 9 algarismos; registros só a cada n₂ passos; τ a partir de 0;
  - janela estacionária (`stationary_fraction` = 0,30, a mesma do C_Q);
  - erros padrão; T∞ e dispersões com jackknife;
  - autocorrelação como razão de médias;
  - misturas pela média do próprio grupo;
  - valores finais em `velocity_statistics.dat`.
- **estatísticas de simulações estáticas** (`5b84038`): com menos de 4 registros,
  só média e variância (sem autocorrelação nem dispersão); a simulação estática
  grava sempre o primeiro passo, qualquer que seja n₂.
- **diagnóstico de densidade** (`b2ed8fe`): com gravidade, `density_fluctuation.plt`
  grava ⟨n⊥²⟩/N do modo de Fourier mais baixo em x, y e z (com h em z), média e
  erro padrão sobre as realizações, a cada n₂ passos (Cunha et al. 2002, eq. 31,
  dividido por N). Função `density_mode` em `diagnostics.f90`.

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
- **Browniano com HI (B17):** u = M·F + M^½·F_B, com M montada uma vez por passo
  (`periodic_mobility_matrix`) e M^½ por Lanczos (8 a 12 produtos, tolerância de
  10⁻³). Até a B16 o ruído era M·F_B, com covariância M·M em vez de M (variância de
  uma partícula errada em 78 % na caixa do teste). Custo na GPU igual ao da B16.
  Magnetização em campo constante (λ = 3, φ = 0,15, α = 1, N = 64, 100 realizações,
  t de 10 a 15): 0,5725 ± 0,0039 sem HI, 0,6070 ± 0,0042 com HI e ruído antigo,
  0,5612 ± 0,0040 com HI e ruído corrigido (mesma semente nas três). Repetição com
  outra semente, t de 15 a 30: 0,5732 ± 0,0025 sem HI e 0,5703 ± 0,0028 com HI e
  ruído corrigido (0,8 erro padrão).
- **Contatos e passo de tempo:** com o Δt automático (2,5·10⁻⁴ nesse caso), a fração
  de pares sobrepostos fica 2 a 3 % maior com HI do que sem HI. Com metade do passo a
  diferença some (razão 0,999 ± 0,009, t de 2 a 6) e a fração sem HI sobe 3 %: é
  erro de discretização do contato, não do ruído. Com o ruído da B16 o excesso
  era de 37 %.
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
- **Rigidez do contato** (B15): `set_contact_stiffness` resolve a constante para
  uma sobreposição esperada de 0,1 raio, com mínimo de 100. Com Pe* = 1 dá 940
  (λ = 1) e 1500 (λ = 5), e o Δt automático cai para 3·10⁻⁴ e 2·10⁻⁴. Se o
  usuário fixa o Δt, a constante fica limitada ao que esse Δt resolve; com
  Δt = 0,01 ela é 100, como antes.
- **O contato filtra-se nas médias?** (φ = 0,20, α = 1, N = 128, contato mole
  com constante 100 contra rígido): M = 0,433/0,431 (λ = 1), 0,537/0,525
  (λ = 2), 0,719/0,647 (λ = 4), com erro de 0,003 a 0,005; com cisalhamento,
  0,369/0,367; na sedimentação Browniana, U = 0,311 ± 0,008/0,322 ± 0,015. Para
  λ ≤ 1, sim; com λ = 4 o contato mole superestima M em 11 %. O rígido custa de
  5 a 8 vezes mais.
- **Arranjo inicial** (B16): antes sobravam de 5 a 50 pares sobrepostos por
  realização (N = 128, φ de 0,05 a 0,20) e g(r) no contato era de 3 a 4. A
  velocidade de sedimentação inicial ficava de 20 a 100 % acima da teoria. Toda
  execução não Browniana anterior guarda essa aglomeração inicial e precisa ser
  refeita; as Brownianas a esquecem no transiente.
- **Sedimentação homogênea:** com a correção de tamanho finito
  1,7601 S(0) (φ/N)^(1/3), a velocidade bate com Brady–Durlofsky a menos de 1 %
  até φ = 0,18, para N de 27 a 1000.
- **Custo:** as forças dipolares diretas rodam em um só núcleo da CPU, mesmo no
  modo OPENACC, e dominam o tempo quando `PERIODIC MAGNETIC FORCES = F`.
- **Soma direta:** por imagem mínima, não reproduz a magnetização de volume,
  porque falta o campo de reação. Use torques de Ewald.
- **Flutuações de velocidade, validação** (`validation/velocity_fluctuations`,
  seção 9.4 da formulação; tabelas e figuras na pasta):
  - autodifusão de esferas duras brownianas sem HI: D/D₀ = 0,916, 0,844 e 0,759
    (±0,02) para φ = 0,05, 0,10 e 0,15, contra 1 − 2φ − 1/N. O contato de Hertz
    dá diâmetro efetivo de 1,91; com φ_ef = 0,87 φ, desvios de 0,6, 1,3 e 2σ.
    Δt/2 e n₂ = 25 não mudam D nem V; T∞ muda (0,031 para 0,018). Com browniano,
    V·T não se soma a 1/Pe*;
  - arranjos aleatórios estáticos com HI (N = 64 a 1728, φ = 0,05): a variância
    dividida pela teoria de Caflisch–Luke periódica (0,5165 e 0,04167 φ S₀ l/a)
    tende a 0,991 ± 0,040 e 0,979 ± 0,073 quando a/l → 0. A soma de Fourier
    direta em Python sobre as mesmas posições confirma a HI do SIMMSUS;
  - partículas livres (N = 64, 128, 256, φ = 0,05, T = 600, `51c9ab4`): a
    variância cai um terço em 50 a 100 a/U_s; ⟨n⊥²⟩/N cai de 0,67 (S₀) para
    0,30–0,36, igual nas três caixas, e fica; anisotropia 2,7–2,8 (aleatório:
    3,1–3,2); T_x = 7,3–7,6; T_z = 25–29 a/U_s (R_z(90) = 0,01–0,07), com
    T_z U′/l = 0,42–0,45; D_zz = 2,05, 3,45 e 5,32 a U_s, D_zz/D_xx = 24–27
    (Ladd: 24). D_zz/(φ^½ (l/a)^{3/2}) = 0,125, 0,149, 0,162, extrapolado em a/l
    para 0,23 ± 0,05 (Cunha 2002: 0,19). Com T = 300 (janela de 90) D e T_z
    ficavam 15–30 % baixos. Duração: 6,6 h, 11 h e 17 h com 8 threads.
  - erros de ajuste: `plot_settling.gnu` usa `noerrorscaling`; `plot_box_size.gnu`
    usa o padrão do gnuplot (erro reescalado por χ²/gl): sem reescala, c₀ =
    0,991 ± 0,069 e 0,979 ± 0,047.
- **Divisor da variância:** o SIMMSUS divide por N; Cunha et al. (2002, eq. 32)
  usam N − 1. Diferença de 1/N; não alterado, decisão do autor.
- **τ(λ) nos três cenários** (`campaigns/tau_M_lambda_rotating/results/`,
  referencial girante, φ = 0,15): a HI torna a relaxação 6 a 13 % mais lenta com
  a B17, contra 15 a 27 % com a B16; metade do efeito da B16 era o ruído. Em
  λ ≥ 4,1 C_Q não chega a zero sem HI nem com a B17 (limites inferiores). Por
  modo: diretor fora do plano 1,05 a 1,38 vezes mais lento com HI (λ ≥ 3,2);
  diretor no plano igual; diretor biaxial +10 %; ordem e biaxialidade dentro de
  2σ. Ângulo de atraso em λ = 5: 46° sem HI, 50° com B17, 58° com B16. A HI do
  SIMMSUS é só translacional (sem HI rotacional).
- **τ(φ) em λ = 3, com e sem HI** (B17, φ = 0,05 a 0,30, mesmas sementes;
  `results/README.md` da campanha): τ total quase constante (máximo em φ = 0,10);
  HI/sem HI = 1,01 a 1,08 até φ = 0,15 e 1,11 a 1,20 acima. Cada modo fica mais
  rápido com φ (grau de ordem 0,28 → 0,16 sem HI), mas os diretores, lentos,
  passam de 68 % para 80 % do peso; os efeitos se compensam. Razões médias com/sem
  HI: grau de ordem 1,23 (sistemático, nas seis φ), diretor fora do plano 1,18
  (cresce com φ), biaxialidade 1,15, diretor biaxial 1,12, diretor no plano 1,04.
  A HI reduz |⟨Q⟩| em ~0,02 e aumenta o ângulo de atraso em 1° a 2°.
- **Tamanho da caixa em λ = 5** (com HI, B17): N = 500 (10 realizações) contra
  N = 128 (50): τ = 1,05 ± 0,12 contra 1,59 ± 0,10 (limites inferiores); diretor no
  plano 0,73 contra 1,71; demais modos a ~1,5σ; |⟨Q⟩| e ângulo iguais; deriva
  0,014 contra 0,033. Em λ ≥ 4, os tempos de N = 128 dependem da caixa.
  Sem HI com N = 500 (24/12): τ = 1,24 ± 0,09; razões com/sem HI em N = 500
  (N = 128): diretor fora do plano 1,07 ± 0,19 (1,38 ± 0,15), diretor no plano
  0,55 ± 0,09 (0,80 ± 0,11), diretor biaxial 1,19 (1,14), demais a ~1σ. O
  efeito da HI no diretor fora do plano em λ = 5 não se confirma na caixa maior;
  a HI acelera o diretor no plano. |⟨Q⟩| −0,08 e ângulo +4° com HI nos dois
  tamanhos.
- **τ(α) e tempo da magnetização** (B17, λ = 3, φ = 0,15, α = 1 a 15, com e sem
  HI, 29/12): τ_Q′/τ_Q,iso ≈ 1,9 a 2,6 em todos os α, máximo de τ_Q′ em α ≈ 2–3
  herdado do dipolo isolado, n_c ≈ 1,42 independente de α. O tempo da
  magnetização no referencial girante (`analyze_magnetization.py`) segue o da
  estrutura em todas as varreduras: τ_M/τ_Q′ = 1,1 a 1,3 em α = 5 e acompanha a
  razão do dipolo isolado com α (2,4 em α = 1, 1,07 em α = 15).
- **τ(λ) em φ = 0,30 com HI** (B17, λ = 1 a 5, 29/12): igual a φ = 0,15 até
  λ ≈ 2,3; em λ = 5, τ_Q′ = 0,62 ± 0,03 contra ≥ 1,59 em φ = 0,15 (todas as
  autocorrelações chegam a zero), |⟨Q⟩| 0,78 contra 0,55, atraso de M 37° contra
  52°; todos os modos mais rápidos (ordem ÷5, diretor no plano ÷3, fora do plano
  ÷2). τ_M/τ_Q′ = 1,13 a 1,23; τ_Q′ ≤ 0,94 τ_B e ≤ 2,4 τ_M,iso. Caixa de 12,1a.
- **Rigidez do contato** (sem HI, φ = 0,15, 30/12; executáveis B17 com
  `target_overlap` 0,2 e 0,05 em `sweep_bin/`): sobreposição média 0,10 / 0,05 /
  0,026 raio. Até λ = 3,2 sem efeito além do erro (mole +9 % em λ = 3,2, 1,8σ);
  |⟨Q⟩| e atraso mudam ≤ 0,03 e 3° em todo λ. Em λ ≥ 4,1 os tempos dependem do
  contato: τ_Q′ = 1,25 / 0,78 / 0,63 (λ = 4,1) e 2,67 / 1,74 / 1,27 (λ = 5), nos
  modos ordem e diretor no plano. Contra λ(1 + 3ε̄/2) (energia do par a
  r = 2 − ε̄) os três contatos caem numa curva só (exceto mole em λ = 4,1, 3,3σ):
  a referência equivale a esferas rígidas com λ ~8 % maior; esferas rígidas:
  τ_Q′ ≈ 0,6 (λ = 4,1) e 1,1 (λ = 5). τ_M/τ_Q′ = 1,05 a 1,28 nos três.
  Atenção: o `run_all.sh` dá as sementes pela posição de λ na lista; o estágio
  duro usou as sementes 2, 3, 1 (a referência, 3, 5, 2).
- **Precisão do B17:** a força determinística sai de `FT − F_browniana` em
  precisão simples, com erro de cerca de 10⁻⁵. Não foi alterado, porque mudaria
  a dinâmica; a decisão é do autor.
- **Descrição matemática completa:** `docs/formulation/simmsus_formulation.tex`,
  com PDF ao lado. É um documento para o usuário do código: não cita testes,
  tags nem histórico. O histórico numérico das correções até a B14 está em
  `git show 7cb0dd5:docs/formulation/simmsus_formulation.tex`, seção 9.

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
`test_dipoles_in_shear` (Fokker–Planck), `test_time_step` (Δt automático e
rigidez do contato), `test_initial_arrangement` (arranjos iniciais) e
`test_brownian_hydrodynamics` (matriz de mobilidade, M^½ e variância do ruído
pelos deslocamentos), `test_velocity_statistics` (registros, janela, erros,
Ornstein–Uhlenbeck, Einstein contra Taylor, browniano livre, misturas, casos
sem flutuação, simulações estáticas e o modo de densidade `density_mode`). A regressão tem quatro casos;
`shear_ewald` cobre cisalhamento, HI e forças de Ewald juntos.

A comparação com tolerância da regressão é frouxa: não detecta um erro de 1 %
no torque da GPU. Quem detecta é `test_parallel_modes`. Entre compiladores, os
arquivos `velocity*.plt` são comparados só no formato, porque os contatos
amplificam os arredondamentos; os `displacement*.plt` são comparados valor a
valor.

A ablação está em `tests/ablation/`. Os comandos estão no README da pasta; os
executáveis B0–B17 são compilados a partir das tags.

### Pendências na GPU (ainda não executadas)

- [x] `make openacc` do branch atual: compila no servidor (dezembro de 2026)
- [x] regressão com `--tol` no build nvfortran, em SERIAL e OPENACC (F0)
- [ ] campanha de ablação B0–B16 (e as próximas tags)
- [x] validação dipolar completa com o código corrigido (B16, ver Fase C)
- [x] varredura τ_M(λ) em `campaigns/tau_M_lambda_rotating/`, refeita na CPU
      com a B16 e a B17 e o Δt automático (resultados em `results/`)

---

## 5. Roteiro

### Fase A: correções dos mecanismos atuais

Cada item vira um commit (e uma tag de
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
- [x] **F21, rigidez do contato** (B15), com `test_time_step` e `test_contact`.
- [x] **F24, arranjo ordenado** para qualquer N, com `test_initial_arrangement`.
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
- [x] **F16, sobreposição inicial** (B16), com `test_initial_arrangement`.
- [ ] **F17 [decisão], fator de estrutura.** A opção só abre o arquivo: remover
      ou implementar S(k).
- [x] Remover o `__pycache__` versionado e revisar o `.gitignore`.

### Fase B: GPU e ablação

- [ ] `make openacc` e regressão com `--tol` a cada marco
- [ ] campanha de ablação com todas as tags, para testar a hipótese de que a
      estatística filtra as correções em propriedades médias Brownianas

### Fase C: validações (pasta `validation/` corrigida)

- [x] **Magnetização de equilíbrio** (`validation/equilibrium_magnetization`):
      α = 1 e λ = 0,5, 1 e 2 contra Langevin e Ivanov–Kuznetsova (MMF2), com
      N = 128 e 50 realizações. Diferença para a MMF2: até 1 % com λ = 0,5;
      até −2 % com λ = 1; +2 % (φ = 0,04), −5 % (φ = 0,20) com λ = 2.
      Com λ = 2 e φ = 0,20, o tamanho da caixa não explica a diferença:
      0,514, 0,522 e 0,518 (±0,003) para N = 32, 128 e 400.
- [x] **Sedimentação** (`validation/sedimentation_velocity`): rede cúbica
      (Hasimoto), arranjos aleatórios (Batchelor, Brady–Durlofsky,
      Richardson–Zaki), efeito de N e partículas livres.
- [x] **Flutuações de velocidade e dispersão**
      (`validation/velocity_fluctuations`, seção 9.4): autodifusão de esferas
      duras, arranjos aleatórios contra Caflisch–Luke e partículas livres contra
      Cunha et al. (2002) e Ladd (1997). Resultados na seção 4.
- [x] **Susceptibilidade complexa** (`validation/complex_susceptibility`,
      formulação §8.3 e §9.2; 24/12): α = 1, N = 128, 50 realizações, ω de 0,5
      a 25 (ωτ_B de 0,33 a 17, τ_B = 2/3). λ = 0 contra a hierarquia exata de
      Brown: 20 valores a ≤ 2,5σ (χ′ ~1 % acima em baixa frequência). λ = 1,
      φ = 0,05 contra Berkov et al. (2009), Eq. 30: aumento estático e
      deslocamento do pico de χ″ corretos (0,182 em ωτ_B = 0,8 contra 0,181);
      para ωτ_B ≥ 1,2, χ″ 1 % a 3,5 % abaixo da teoria e χ′ até 5,5 %: a
      simulação aumenta χ″ menos que a teoria em alta frequência. HI não muda
      χ (≤ 2,4σ). Teoria em `theory.awk` (RK4 em awk; Brown com 24 momentos).
- [ ] **Casos novos sugeridos:**
  - difusão translacional e rotacional livre (D* = 1/Pe*, D_r* = 3/(4Pe*)).
    A translacional livre já está em `test_velocity_statistics`;
  - campo rotativo de partícula isolada (frequência crítica);
  - cisalhamento: rotação de Jeffery de esfera, ω = −γ̇/2.
- [x] README principal, de `validation/` e de `benchmarks_HPC/` reescritos para
      o usuário, sem referência a testes ou ao desenvolvimento. Manter assim.

### Fase D: documentação e versão

- [ ] Atualizar `docs/formulation/simmsus_formulation.tex` e o PDF após cada
      mudança da física, em linguagem para o usuário.
- [ ] Merge `dev-2026` → `main` e tag `v2026.0`.

### Fase E: novas implementações (cada uma em `feat/<nome>`)

- [x] **Browniano consistente com flutuação-dissipação com HI** (B17), por Lanczos.
      Falta validar pela difusão de pares.
- [ ] **HI rotacional.** Mobilidade grande M_UF, M_UL, M_ΩF, M_ΩL (RPY),
      periódica por Ewald. Torques passam a gerar translação e
      vice-versa. Validar contra soluções exatas de duas esferas e contra
      resultados de rede.
- [ ] Ideias adicionais do autor (markdown a ser fornecido).

---

## 6. Como retomar uma sessão (Claude Code no servidor)

1. `git switch dev-2026 && git pull --ff-only`
2. Ler este arquivo.
3. Ver o último item marcado no roteiro e o `git log --oneline -15`.
4. Propor o plano do próximo item ao autor, em português, antes de editar o
   código.
