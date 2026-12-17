# Plano de recomeço das simulações (viagem de 17 a 20/12/2026)

Para usar se a energia cair ou se as máquinas estiverem desligadas na volta.
Nada precisa ser refeito do zero: as simulações prontas ficam no disco e só as
que estavam rodando recomeçam de t = 0 (perda máxima de umas 5 horas).

## 1. Recomeço rápido

No servidor L2C, depois de ligar a máquina:

```bash
cd /mnt/dados/simmsus
ls campaigns                      # se der erro, o disco não montou: sudo mount /mnt/dados
nvidia-smi                        # a placa de vídeo tem de aparecer
cd campaigns/tau_M_lambda_rotating
./run_all.sh status               # o que está pronto e o que está rodando
./run_all.sh start                # retoma de onde parou
```

O `start` pode ser repetido sem risco: se a fila já estiver rodando, ele só
avisa. O terminal pode ser fechado. As mensagens ficam em `sweep_bin/all.log`.

| O que aparece | O que fazer |
|---|---|
| `nvidia-smi` falha | reiniciar a máquina; se persistir, reinstalar o driver da NVIDIA |
| `ERROR: sweep_bin/simmsus_B17.ex not found` | copiar `sweep_bin/simmsus_B17_candidate.ex` com esse nome |
| `WARNING: something failed` | ver o `simmsus.log` da pasta indicada e repetir o `start` |
| uma pasta sem o arquivo `finished` | normal: o caso será refeito |

Pelo Claude Code: abrir em `/mnt/dados/simmsus` e pedir *"Leia
docs/dev/RESTART_PLAN.md e retome de onde paramos"*.

## 2. Fila de simulações

`run_all.sh` roda as etapas nesta ordem. Todas com α = 5, ω = 1, t = 60; com
N = 128 e 50 realizações, exceto a última (N = 500, 10 realizações).

| Etapa (pasta) | Casos | HI | Ruído | Duração | Término previsto |
|---|---|---|---|---|---|
| `sweep_lambda_B16_hi` | 10 λ, φ = 0,15 | sim | antigo | 18 h | 17/12, 11h |
| `sweep_lambda_B16_nohi` | 10 λ, φ = 0,15 | não | não se aplica | 11 h | 17/12, 22h |
| `sweep_lambda_B17_hi` | 10 λ, φ = 0,15 | sim | corrigido | 16 h | 18/12, 14h |
| `sweep_phi_B17_hi` | 6 φ, λ = 3 | sim | corrigido | 9 h | 18/12, 23h |
| `sweep_phi_B17_nohi` | 6 φ, λ = 3 | não | não se aplica | 7 h | 19/12, 6h |
| `sweep_lambda_B17_hi_N500` | λ = 5, φ = 0,15 | sim | corrigido | 7 h | 19/12, 13h |

Margem de 10 a 20 %. λ: 1 a 5 em 10 valores. φ: 0,05 a 0,30 em 6 valores.
Ao fim de cada etapa a análise é gravada em `<pasta>/analysis/`. Para refazê-la:
`./analyze_relaxation.py <pasta>`.

As pastas `sweep_*` e os executáveis em `sweep_bin/` **não vão para o GitHub**:
só existem no disco `/mnt/dados` do servidor.

## 3. Ruído Browniano corrigido (B17)

- [x] Testes unitários e regressão em gfortran, ifx, OpenMP e GPU (`make test-all`)
- [x] Teste físico: magnetização de equilíbrio com e sem HI, diferença de 2,0 erros
      padrão (critério: menor que 3; com o ruído antigo era 6,0)
- [x] Commit, tag `ablation-B17`, push e executável em `sweep_bin/simmsus_B17.ex`
- [ ] **Repetição do teste físico** com outra semente e o dobro do tempo, porque 2,0
      não é folgado. Para ver o resultado:

  ```bash
  cd /mnt/dados/simmsus/campaigns/tau_M_lambda_rotating
  ./check_equilibrium.sh compare sweep_equilibrium/seed77
  ```

  Se `nohi/finished` ou `new/finished` não existir nessa pasta, o teste foi
  interrompido. Para refazer um caso (umas 3 h):

  ```bash
  cd sweep_equilibrium/seed77/new      # ou nohi
  ../../../sweep_bin/simmsus_B17_candidate.ex > simmsus.log 2>&1 && touch finished
  ```

  Se a diferença passar de 3 erros padrão, as varreduras com ruído corrigido
  (`sweep_*_B17_hi*`) não devem ser usadas antes de achar a causa.

## 4. Depois das simulações

1. Comparar τ(λ) nos três cenários: sem HI, HI com ruído antigo e HI com ruído
   corrigido; também por tipo de flutuação (`analysis/components.dat`).
2. Comparar τ(φ) com e sem HI em λ = 3. Em φ = 0,25 e 0,30 vale a tendência: o
   modelo não tem lubrificação.
3. Ver se a caixa é grande o bastante em λ = 5 (N = 128 contra N = 500).
4. Fazer os gráficos de τ e dos tempos das componentes contra λ e φ.
5. Continuar o roteiro de `NEXT_SESSION.md` (F18, F14 e F15).
