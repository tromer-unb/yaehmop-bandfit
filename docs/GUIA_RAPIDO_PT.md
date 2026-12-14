# Guia prático em português — do CIF e PNG às bandas YAeHMOP

**Para quem tem um CIF, uma figura de bandas e quer ajustar e reproduzir o espectro de um material.** Este é o fluxo individual para semicondutores não magnéticos com gap positivo e referências de 2, 4, 6 ou 8 bandas. O exemplo abaixo usa o nome MoS2, mas o **CIF e o PNG são fornecidos pelo leitor**. Não é uma reprodução automática de DFT a partir do CIF.

## 0. Interface gráfica

Quem prefere janelas a linha de comando pode usar a interface gráfica:

~~~bash
./install.sh                      # uma vez: cria o ambiente conda yaehmop-bandfit (com PySide6)
conda activate yaehmop-bandfit
python band_fit_gui.py
~~~

A janela tem a lista de tarefas à esquerda, o formulário da tarefa no meio e o painel **Runs** à
direita (estado, tempo, chamadas e melhor custo de cada ajuste; para o ajuste selecionado, o *Log*, o
gráfico de *Progress* ao vivo e os *Results*: todas as figuras e as métricas). Cada campo tem dica e
uma lista ▾ de valores típicos; *Show command* mostra a linha de comando equivalente.

- **Fit to image** (figura + estrutura): escolha a estrutura e a figura (PNG/JPEG/TIFF/WebP ou CSV), os
  limites de energia e o caminho k (ou um *standard path*), *Preview* para conferir as curvas lidas,
  *Run fit*. No fim, as bandas EHT aparecem desenhadas sobre a sua figura. Para testar:
  *Load INI* → `examples/gui_mos2/MoS2_2bands.ini`, estrutura `MoS2_monolayer.vasp`, figura
  `MoS2_PBE_2bands.png` (MoS₂ monocamada, RMSE 0,074 eV em ~1 min).
- **Fit to DFT**: escolha a pasta do cálculo de bandas (pacote detectado: VASP, QE, SIESTA, FHI-aims,
  Wannier90), *Preview*, *Run fit*. Metais: a interface oferece `objective = metal`. Spin polarizado:
  *Fit both spins* ajusta up e down juntos e gera `huckel-SP.dat`.
- **Family fit** (uma tabela para vários sistemas): *Add DFT folders…* (várias pastas de uma vez) ou
  *Add picture member…*, papel train/test, peso e chaves por membro na tabela, configurações comuns
  acima, modo (*Fit*, *Validate only*, *Prepare only*, *Evaluate an earlier fit*) e *Run*; o manifesto
  YAML é escrito sozinho (*Show YAML*, *Save*, *Load…*).
- **Spin-orbit**, **Spin combine**, **Frozen transfer**, **Compare strategies** e **Image tools**.

Ao terminar um ajuste abre uma janela com a comparação contra os dados originais. Detalhes em
[GUI.md](GUI.md).

**Idioma:** a interface existe em inglês, português, espanhol, alemão, francês e russo. Use o menu *Language*
(a escolha fica salva) ou `BANDFIT_LANG=pt python band_fit_gui.py`; na primeira abertura vale o idioma do sistema.
A ajuda das opções de linha de comando e os logs continuam em inglês.

**Ajustes mais rápidos (novembro de 2026):** `overlap_radius = auto` (em `[fit]` ou
`--overlap-radius auto`) escolhe por sistema o menor raio das somas de rede convergido; os otimizadores
de população (CMA-ES, DE, GA, Bayes) avaliam cada geração em paralelo (`--parallel`, padrão: núcleos /
sistemas); `--optimizer alternating` alterna etapas com o YAeHMOP e etapas rápidas em numpy em que só
Hii e K mudam (S(k) em cache). No anatase TiS₂ uma avaliação caiu de 1,1 s para 64 ms (13 ms nas etapas
rápidas). Para slabs 2D, onde o YAeHMOP já é barato, use `cmaes` com população paralela.

## 1. Instalar e colocar os arquivos

~~~bash
git clone https://github.com/tromer-unb/yaehmop-bandfit.git
cd yaehmop-bandfit

python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt

mkdir -p inputs/MoS2
cp /caminho/do/arquivo/structure.cif inputs/MoS2/structure.cif
cp /caminho/da/imagem/bands.png inputs/MoS2/bands.png
cp examples/configs/material_2bands_template.ini inputs/MoS2/file.ini
~~~

**Dados DFT brutos como referência:** em vez da imagem, indique a pasta do cálculo de bandas e o pacote: `python USER_WORKFLOW/bands_fit.py config.ini --dft-dir caminho/bands --dft-code vasp` (ou `qe`, `siesta`, `aims`). O programa lê os autovalores, os pontos k, a estrutura e o número de bandas ocupadas direto dos arquivos. Todo ajuste gera a pasta `fitting/` com os parâmetros de Hückel, a figura de comparação (referência em azul, Hückel em vermelho tracejado, erros na figura) e o Hamiltoniano e a matriz de overlap do YAeHMOP em texto: `huckel-NP.dat` e `basis_set-NP` no formato do WanTiBEXOS (H(R) e S(R)) e `hamiltonian_overlap_k.dat` (H(k) e S(k) nos pontos de alta simetria). Detalhes em [DFT_REFERENCE.md](DFT_REFERENCE.md); exemplos reais em `validation/`.

No lugar do CIF pode ser usado o arquivo de estrutura do **VASP** (POSCAR/CONTCAR/OUTCAR/vasprun.xml), do **Quantum ESPRESSO** (entrada do pw.x com qualquer `ibrav`, ou saída), do **SIESTA** (.fdf/.XV/.STRUCT_OUT) ou do **FHI-aims** (geometry.in/saída). O formato é detectado sozinho; para forçar, use `--structure-format`. Detalhes em [STRUCTURE_FORMATS.md](STRUCTURE_FORMATS.md).

Edite **inputs/MoS2/file.ini**. Ele deve conter os limites de energia da sua imagem (**emin**, **emax**), **a trajetória real no espaço recíproco** do seu cálculo DFT, os rótulos e **n_pairs**. O template usa Γ–M–K–Γ e −6/+6 eV **como exemplo, não como informação determinada automaticamente de todo CIF**.

Para calcular espectros EHT de verdade, use o **nosso fork do YAeHMOP, [ac-dias/yaehmop](https://github.com/ac-dias/yaehmop)**: é ele que deve ser usado no fitting. `./install.sh --build-yaehmop` compila o fork e guarda o caminho no ambiente conda. O fork é o YAeHMOP original mais orbitais p double-zeta (necessários para `--basis-dz X:p`, por exemplo o acoplamento entre camadas de materiais lamelares), spin polarizado, acoplamento spin-órbita e correções; com tabelas single-zeta dá exatamente as bandas do original. O YAeHMOP original ignora sem aviso o segundo expoente p, e o BandFit para com erro nesse caso. Para usar uma compilação já existente, indique os caminhos:

~~~bash
export YAEHMOP_BIND=/caminho/para/yaehmop/bind
export YAEHMOP_PARAM_FILE=/caminho/para/yaehmop/eht_parms.dat
~~~

## 2. Conferir e padronizar o PNG (sem fazer fitting)

~~~bash
python USER_WORKFLOW/inspect_png.py inputs/MoS2/bands.png \
  --outdir outputs/inspecao

python USER_WORKFLOW/bands_fit.py \
  inputs/MoS2/structure.cif inputs/MoS2/file.ini \
  --prepare-only --outdir outputs/MoS2
~~~

**Abra outputs/MoS2/reference_prepared/extraction_preview.png.** Verifique visualmente se as curvas extraídas correspondem às curvas e aos cruzamentos visíveis da fonte.

Se o programa não identificar as cores, informe o retângulo e os tons reais do gráfico:

~~~bash
python USER_WORKFLOW/prepare_band_png.py inputs/MoS2/bands.png \
  --mode colors --n-pairs 1 \
  --emin -6 --emax 6 \
  --bbox 110,80,920,650 \
  --colors '#c82d37,#1c7ad5' \
  --outdir outputs/MoS2_png
~~~

**Os números de bbox e as cores acima são ilustrativos.** O comando cria **bands_2_layers.png**, **extracted_curves.csv**, **extraction_preview.png** e **extraction_qa.json**. O PNG em camadas é padronizado e codifica bandas diferentes em bits diferentes do mesmo pixel. **Ele não recupera linhas que estão totalmente ocultas na imagem.**

## 3. Fazer o ajuste individual (executa o YAeHMOP)

~~~bash
python USER_WORKFLOW/bands_fit.py \
  inputs/MoS2/structure.cif inputs/MoS2/file.ini \
  --pairs 1 --budget 400 \
  --outdir outputs/MoS2
~~~

Resultados:

| Arquivo | O que fornece |
|---|---|
| outputs/MoS2/bands_comparison.png | Curvas DFT e EHT sobrepostas |
| outputs/MoS2/bands_comparison.pdf | Mesma comparação em PDF |
| outputs/MoS2/bands_comparison.csv | Bandas numéricas e suas diferenças |
| outputs/MoS2/fit/param_best_native.dat | Tabela atômica nativa ajustada |
| outputs/MoS2/fit/fit.json | Otimização e parâmetros incluindo K |
| outputs/MoS2/run_summary.json | RMSE, K, configurações e procedência |

**--pairs 1 = 1V+1C**, **--pairs 2 = 2V+2C**, **--pairs 3 = 3V+3C**, **--pairs 4 = 4V+4C**. Para aumentar o número de bandas, a referência precisa conter esse número de curvas verdadeiras.

## 4. Reproduzir TODAS as bandas do Hamiltoniano físico, sem reajustar

~~~bash
python USER_WORKFLOW/bands_fit.py \
  inputs/MoS2/structure.cif inputs/MoS2/file.ini \
  --from-fit outputs/MoS2/fit/fit.json \
  --outdir outputs/MoS2_full
~~~

O comando gera **bands_full.png**, **bands_full.pdf**, **bands_full.csv** e **bands_full.npz**. CSV/NPZ incluem todos os autovalores orbitais físicos calculados; **as bandas não selecionadas para fitting não foram otimizadas diretamente**.

## 5. Quando usar CSV em vez do PNG?

Se as curvas do PNG estão sobrepostas, incompletas ou da mesma cor, prefira energias tabuladas. Um exemplo de **estrutura** de arquivo:

~~~csv
x,band_1,band_2
0.00,-1.20,1.80
0.05,-1.25,1.75
0.10,-1.31,1.70
~~~

O arquivo completo precisa de ao menos 15 linhas, com x crescente de 0 até 1 e bandas ordenadas por energia. Salve como **inputs/MoS2/bands.csv** e execute:

~~~bash
python USER_WORKFLOW/bands_fit.py \
  inputs/MoS2/structure.cif inputs/MoS2/file.ini \
  --image inputs/MoS2/bands.csv --mode csv \
  --pairs 1 --budget 400 \
  --outdir outputs/MoS2_csv
~~~

No GitHub atual, **--image e --png são aliases da mesma opção**.

## 6. Transferibilidade e casos especiais

Para **apenas visualizar** experimentos arquivados de transferência, sem executar DFT ou fitting:

~~~bash
python3 quick.py chemical-transfer
python3 quick.py transfer
~~~

Para uma tabela compartilhada por vários materiais use o **family_fit.py** (seção 7 e [FAMILY_FIT.md](FAMILY_FIT.md)): aceita pastas DFT de qualquer código (com gap ou metálicas, spin polarizadas), figuras e CSV, papéis train/test e, por membro, peso, raio de overlap e pesos do objetivo. O protótipo antigo **parameter_fitter/fit_shared.py** traça todos os orbitais (não o contrato de 2/4/6/8 bandas); agora também grava `systems/<nome>/fitting/` com H(R) e S(R). Veja o [guia específico](SHARED_FITTING.md).

O ajuste por imagem exige bandas e gap identificáveis, uma base orbital suportada e um caminho k correto. Grafeno com cone de Dirac, metais, sistemas magnéticos e SOC precisam de tratamento especializado. O patch de dupla-zeta **2p do carbono** é experimental, separado do executável original e não valida automaticamente bases duplas de outros elementos.

**Mais detalhes:** [guia completo em inglês](FIT_YOUR_MATERIAL.md), [entrada de imagens](IMAGE_INPUT.md), [flags](CLI_REFERENCE.md) e [instalação](INSTALLATION.md).


## 7. Novos comandos: escolha, transferência congelada e uma família de materiais

Para entender qual caminho iniciar, sem rodar YAeHMOP:

~~~bash
python USER_WORKFLOW/strategy_advisor.py --cif SEU.cif --reference bandas.png   --goal direct --electronic semiconductor --bands auto
~~~

**Modo DIRETO:** já descrito nas seções anteriores. Ajusta o parâmetro para o material informado a partir de seu PNG/CSV DFT calibrado.

**Modo TRANSFERÊNCIA CONGELADA:** primeiro ajuste o sistema fonte e guarde outputs/fonte/run_summary.json. Em outro CIF com referência própria, faça:

~~~bash
python USER_WORKFLOW/frozen_transfer.py ALVO.cif ALVO.ini   --source-run outputs/fonte/run_summary.json --pairs 1   --outdir outputs/alvo_congelado
~~~

O programa reaplica exatamente a tabela e K da fonte, calcula o espectro físico com o YAeHMOP uma única vez e mede o RMSE das 2 bandas, sem nova otimização. Saídas: bands_comparison.png, bands_full.npz, transfer_report.json e QA do PNG. **Isso não equivale a teste cego se o alvo já influenciou o desenvolvimento anterior.** Novos elementos ausentes da tabela da fonte não podem ter parâmetros adivinhados.

**Modo FAMÍLIA:** para ajustar **um vetor compartilhado** em dois ou mais CIFs e avaliar outro CIF totalmente reservado:

~~~bash
cp examples/transfer/family_template.yaml familia.yaml
# Edite nomes, CIFs, PNGs/CSV, INIs e role: train/test.
python USER_WORKFLOW/family_fit.py familia.yaml --validate-only
python USER_WORKFLOW/family_fit.py familia.yaml --prepare-only --outdir outputs/familia
# Confira todas as prévias de bandas de treino.
python USER_WORKFLOW/family_fit.py familia.yaml --fit --budget 400 --outdir outputs/familia
~~~

**Parâmetros fixos (`freeze`):** `freeze: Ti K` no manifesto (ou `--freeze "Ti K"`, `[fit] freeze` no INI) mantém os parâmetros no valor de partida (`start_from` e seu K; com uma tabela avulsa, informe `start_K`) e ajusta só o resto. Aceita `K`, um elemento (`Ti`), uma camada (`Ti:d`) ou um parâmetro (`S:p:zeta1`). Serve para levar um elemento de uma composição para outra: Ti e K do TiS₂ fixos, só o Se ajustado no TiSe₂.

Referências de teste só são abertas para calcular os erros **depois** de congelar os parâmetros. As referências de treino devem possuir 2, 4, 6 ou 8 curvas selecionadas por entrada de acordo com n_pairs.

**PNG:** qualquer raster comum precisa informar eixos em eV, caminho k do CIF e curvas identificáveis. O bands_N_layers.png é gerado automaticamente como 8-bit com um bit para cada banda, preservando cruzamentos **já observados**. Não reconstrói curvas totalmente escondidas. Prefira CSV para curvas coincidentes. Veja [guia do PNG](PNG_STANDARD.md) e [início completo](START_HERE.md).

**Limite físico:** esse fluxo público não trata automaticamente metais 1T, cone de Dirac do grafeno ou SOC. A P27/P28 demonstrou que menor erro de bandas pode piorar a superfície de Fermi. Não misture otimização direta com transferência e não atribua validade universal ao modelo.