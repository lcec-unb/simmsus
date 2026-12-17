# Ablação das correções do SIMMSUS

Esta campanha mede o efeito de cada correção física sobre propriedades médias da suspensão (magnetização, velocidade de sedimentação, ordem nemática e sobreposição de partículas). Cada executável acrescenta uma correção ao anterior:

| Executável | Tag | Conteúdo |
|---|---|---|
| B0 | `ablation-B0` | código original + semente controlável + diagnósticos (sem mudança física) |
| B1 | `ablation-B1` | + contorno periódico (faces inferiores refletiam as partículas) |
| B2 | `ablation-B2` | + repulsão/contato funcionando (antes, partículas totalmente penetráveis) |
| B3 | `ablation-B3` | + imagem mínima na força e no torque dipolares diretos |
| B4 | `ablation-B4` | + gerador aleatório semeado uma única vez |
| B5 | `ablation-B5` | + λ padrão (μ₀m²/4πd³kT) em todos os caminhos e somas recíprocas de Ewald corrigidas |
| B6 | `ablation-B6` | + gerador aleatório próprio (xoshiro128**): mesma física, outras sequências; serve de controle estatístico |
| B7 | `ablation-B7` | + soma recíproca das interações hidrodinâmicas com cos(k·r) (antes era nula) |
| B8 | `ablation-B8` | + tensor de Rotne–Prager para pares sobrepostos na HI |
| B9 | `ablation-B9` | + força e torque dipolares saturados no contato para pares sobrepostos |
| B10 | `ablation-B10` | + cisalhamento: rotação e velocidade com inércia relaxam para o escoamento local |
| B11 | `ablation-B11` | + Lees–Edwards: deformação acumulada, redes inclinadas e salto nas faces em z |
| B12 | `ablation-B12` | + forças dipolares de Ewald calculadas antes da soma de forças |
| B13 | `ablation-B13` | + rotação exata dos dipolos |
| B14 | `ablation-B14` | + sem relaxação rotacional quando não há inércia de partícula |
| B15 | `ablation-B15` | + constante do contato de Hertz calculada pelas forças |
| B16 | `ablation-B16` | + arranjo inicial aleatório sem sobreposição |
| B17 | `ablation-B17` | + ruído Browniano consistente com as interações hidrodinâmicas |

## Como rodar (máquina com GPU)

```bash
cd tests/ablation
./build_binaries.sh openacc      # compila bin/B0.ex ... bin/B17.ex a partir das tags
./run_ablation.sh                # roda em segundo plano, um caso após o outro
tail -f runs/ablation.log        # acompanhar
python3 analyze_ablation.py runs # relatório e gráficos (pode rodar a qualquer momento)
```

- O mesmo comando `./run_ablation.sh` **retoma** a campanha: as execuções já concluídas são puladas.
- Para restringir: `BINS="B0 B4" CASES="M1_phi0.15 S1_phi0.10" ./run_ablation.sh`.
- `./run_ablation.sh --quick` roda uma versão minúscula (N = 64, 4 realizações, SERIAL), só para testar o pipeline.
- Os arquivos `velocity*.plt` e `position*` são apagados ao fim de cada execução, para economizar disco.

## Casos

Derivados das validações em `validation/` (N = 500, 100 realizações, mesma semente para todos os executáveis):

- **M1_phi\*:** validação dipolar (Browniano, sem HI, λ = 1, α = 1, torques de Ewald), φ = 0,05; 0,10; 0,15; 0,20.
- **M2_lambda\*:** φ = 0,15, λ = 3 e 5. O ponto λ = 1 é o caso `M1_phi0.15`.
- **S1_phi\*:** validação de sedimentação (HI), φ = 0,05; 0,10; 0,20.

## Resultado

`runs/ablation_report.md` traz, para cada caso e executável, a média nos últimos 30 % da simulação com **erro padrão entre as realizações independentes**, e o efeito Δ de cada correção com a significância z = |Δ|/σ_Δ. **z > 3** indica um efeito estatisticamente resolvido. Os gráficos `runs/ablation_*.png` mostram M(φ), φ·M(φ) com as curvas de Langevin e Ivanov–Kuznetsova, M(λ), U(φ) e a fração de pares sobrepostos.
