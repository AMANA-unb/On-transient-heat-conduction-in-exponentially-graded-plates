# Revisão final do Coutinho

## Objetivo

Conferir se o pacote reproduz os resultados do manuscrito e se o texto atribui a cada verificação o alcance correto. Os programas já devem estar prontos: a revisão consiste em executá-los, examinar o relatório e conferir os pontos abaixo. As fórmulas e os métodos estão descritos em [NUMERICAL_METHODS.md](NUMERICAL_METHODS.md).

## 1. Executar a reprodução

Com Python 3.12 e as dependências instaladas conforme o [README](../README.md), execute na raiz do repositório:

```bash
python reproduce.py --output-dir output --check
```

Abra `output/verification_report.md`; o relatório estruturado correspondente é `output/verification_report.json`. O argumento `--check` faz o comando falhar se alguma verificação não passar. Para a Tabela 1, consulte também `output/table1.json`, `output/table1_full_precision.csv` e `output/table1.tex`. Registre a versão do código e o ambiente usados na execução. Caso o comando falhe, guarde a mensagem de erro e devolva esse ponto para correção.

## 2. Conferir as hipóteses físicas e a solução

- [ ] **Dois modelos:** com $k=k_0e^{\lambda x}$, verificar que $C=C_0$ implica $a=a_0e^{\lambda x}$, enquanto $a=a_0$ implica $C=C_0e^{\lambda x}$. Ambos têm o mesmo perfil estacionário.
- [ ] **Coeficiente modal:** conferir as identidades de integração por partes que levam a $c_n=1/[\mu_nD'(\mu_n)]$, com $D(\mu)=X(1,\mu)$ e normalização $X_\xi(0,\mu)=1$.
- [ ] **Derivada:** conferir que $D'$ é tomado em relação a $\mu$, incluindo $\mathrm{d}\beta/\mathrm{d}\mu=\beta/(2\mu)$ e $B_1'=B_0-B_1/z$. O sinal de $\Lambda$ permanece no denominador da expressão de $X$; somente $\beta$ usa $|\Lambda|$.
- [ ] **Passo de Wang:** preservar a descrição de $\Delta t=1\,\mathrm{s}$ como o passo adotado a partir do caso homogêneo informado na referência. A aplicação ao operador espacial contínuo explica a compatibilidade com os números publicados à precisão disponível.

## 3. Conferir a Tabela 1 e a precisão declarada

- [ ] Os parâmetros são $L=4\,\mathrm{cm}$, $\xi=1/4$, $\Lambda=2$, $a_0=0.17\,\mathrm{cm^2\,s^{-1}}$ e $h=17/1600$; os seis tempos são 10, 20, 30, 40, 50 e 60 segundos.
- [ ] As temperaturas aparecem com **quatro casas decimais**. Os erros percentuais usam os valores **antes do arredondamento** e aparecem com **três algarismos significativos**.
- [ ] A seleção dos modos usa 40 dígitos de trabalho e limite de cauda $10^{-18}$. Os máximos esperados entre os seis tempos são 18 modos para backward Euler, 32 para Padé $[2/3]$ e 4 para a propagação exponencial. Conferir no relatório a cauda aceita e a do número anterior de modos.
- [ ] Os seis resultados de backward Euler reproduzem os seis valores de Wang com quatro casas. A coluna atribuída a Sladek está identificada como leitura gráfica reportada por Wang.
- [ ] A verificação independente por volumes finitos usa **8192 intervalos e 64 modos da matriz**, após subtrair o estado estacionário discreto. O registro de referência tem 18 concordâncias em oito casas decimais e diferença máxima aproximada de $1.62079\times10^{-9}$, coerente com o limite descritivo de $1.7\times10^{-9}$ no artigo.
- [ ] O texto mantém separados o controle da cauda espectral e a comparação por volumes finitos. A comparação em oito casas verifica as temperaturas amostradas; os erros muito menores de Padé são sustentados pelo cálculo espectral de alta precisão. Os limites de cauda não abrangem arredondamento de máquina nem erro de cálculo dos autovalores.

Pontos rápidos de conferência em $t=10\,\mathrm{s}$: temperatura exata de capacidade constante $0.4093$; backward Euler $0.3915$; erro de backward Euler $4.37\%$; erro de Padé $[2/3]$ $3.67\times10^{-6}\%$.

## 4. Conferir a Figura 2

- [ ] O painel (a) mantém a mudança de ordem dos fatores em $z=15$: Padé $[2/3]$ fica mais próximo da exponencial para $0<z<15$; backward Euler fica mais próximo para $z>15$.
- [ ] O painel (b) é descrito como **estimativa** do máximo espacial: 1024 modos, 1001 pontos, refinamento dos candidatos locais entre os pontos vizinhos e todos os 60 passos de tempo. Os fatores espaciais e as somas usam precisão dupla; somente as diferenças temporais dos primeiros 32 modos usam 60 dígitos no cálculo principal.
- [ ] A comparação com 2048 modos conserva três algarismos significativos dos máximos em 1, 10 e 60 segundos. Ela não constitui certificação do supremo contínuo.
- [ ] Para Padé $[2/3]$, conferir aproximadamente $3.86\times10^{-2}$ em 1 segundo, próximo de $\xi=0.936$, e $3.89\times10^{-8}$ em 10 segundos.
- [ ] Em **17 segundos**, o dado usado no gráfico é **`7.523531e-9`**. O cálculo direto com 60 dígitos no ponto estimado fornece aproximadamente `7.52353051425531e-9`, que determina esse arredondamento.

## 5. Conferir a Figura 3

- [ ] Em $t=10\,\mathrm{s}$, $\Lambda=2$ e $\xi=1/4$, os dois modelos dão $0.4093$ e $0.1913$, correspondendo a $89.95\%$ e $42.04\%$ de seus valores estacionários locais.
- [ ] A variação do sinal de $\Lambda$ mantém fixos **$L$, $k_0$ e $a_0$ na borda fria**. O alvo de $t_{90}$ é $0.9S(1/4;\Lambda)$ para cada gradação.
- [ ] Para difusividade constante, conferir a identidade de simetria de $\theta/S$ e os tempos $t_{90}(-2)=t_{90}(2)=25.50\,\mathrm{s}$.
- [ ] Para capacidade constante, conferir $t_{90}(2)=10.02\,\mathrm{s}$, $t_{90}(-2)=78.66\,\mathrm{s}$ e a razão $7.85$. Em $\Lambda=0$, os dois modelos devem coincidir.

## 6. Devolver a revisão

Registrar apenas o resultado e os ajustes concretos necessários:

```text
Versão do código revisada:
Ambiente informado no relatório:
Reprodução completa: concluída / falhou em ...
Fórmulas e hipóteses: conferidas / ajustar ...
Tabela 1 e precisão: conferidas / ajustar ...
Figuras 2 e 3: conferidas / ajustar ...
Parecer final: pronto para a etapa seguinte / corrigir os itens listados.
```

Para cada divergência, informar o arquivo, o resultado observado e o esperado. A revisão numérica e científica pode ser concluída com a execução fornecida e a leitura dos resultados; as correções de implementação ficam com quem prepara o pacote.
