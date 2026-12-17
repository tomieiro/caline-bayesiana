# Base matemática para modelagem bayesiana a partir de texto

## Variáveis e distribuição conjunta

Defina o espaço de cada variável aleatória $X_i$, a população e o instante em que ela é observada. Por exemplo, a taxa de falha por dia e a taxa de falha por acionamento representam quantidades distintas. Uma observação fornece um valor de uma variável e pode alterar a distribuição das demais. Um nó latente tem domínio e distribuição, ainda que nenhum valor seu esteja disponível na consulta.

Uma rede bayesiana associa as variáveis $X_1,\ldots,X_n$ aos nós de um grafo dirigido acíclico $G$. Escreva $\mathrm{Pa}(i)$ para o conjunto de pais de $X_i$. Pela propriedade de Markov local, dados os pais de $X_i$, o nó é independente dos demais não descendentes. Aplicando essa propriedade à regra da cadeia em uma ordem topológica, obtém-se

$$
p(x_1,\ldots,x_n)
=\prod_{i=1}^n p(x_i\mid x_{\mathrm{Pa}(i)}).
$$

Para raízes, o fator é marginal. A normalização local garante a normalização global. Na soma da conjunta, elimine os nós em ordem topológica inversa. No momento de eliminar um nó, nenhum fator remanescente de seus filhos depende dele, e a soma do seu próprio fator é um. A mesma operação usa integrais para variáveis contínuas com densidade.

Separar falha real, leitura do sensor e registro da leitura permite distinguir o processo, o erro de medição e a perda de dados. Se a ausência de registro carregar informação, inclua um indicador de observação quando houver base para especificar as suas dependências. Um estado como `desconhecido` faz sentido quando for uma saída real do processo de observação. Na inferência comum, uma variável sem evidência é marginalizada.

Descreva o domínio antes de transformar faixas em categorias. Por exemplo, temperaturas inferiores a $38$ e temperaturas maiores ou iguais a $38$ formam uma partição. O limiar deve corresponder ao fenômeno ou à decisão de interesse. Se a ordem temporal for relevante, indexe os nós por instante e indique de quais instantes cada fator depende.

## Independência e orientação

Um caminho fica ativo dado um conjunto de observações $Z$ quando todo nó intermediário que seja um não colisor estiver fora de $Z$ e cada colisor tiver a si mesmo ou ao menos um descendente em $Z$. Se todos os caminhos entre dois conjuntos disjuntos de nós estiverem bloqueados, os conjuntos são d-separados por $Z$, o que implica independência condicional nas distribuições que fatoram no grafo.

| Motivo local | Consequência no caminho |
| --- | --- |
| Cadeia $A \to B \to C$ | Observar $B$ bloqueia o caminho entre $A$ e $C$. |
| Causa comum $A \leftarrow B \to C$ | Observar $B$ bloqueia o caminho entre $A$ e $C$. |
| Colisor $A \to B \leftarrow C$ | O caminho está bloqueado até que se observe $B$ ou um descendente seu. |

Avalie também caminhos alternativos. A abertura de um caminho permite associação, cujo valor depende dos parâmetros. Um efeito comum, como um alarme acionado por falha ou teste, pode induzir associação entre falha e teste quando o alarme é observado. Filtrar a amostra a partir do efeito comum pode criar o mesmo tipo de seleção.

A direção de uma aresta em um modelo probabilístico pode vir de um mecanismo conhecido, da ordenação temporal ou da escolha de fatoração. Por exemplo, $p(a,b)=p(a)p(b\mid a)=p(b)p(a\mid b)$. O relato de uma associação entre $A$ e $B$ admite as duas fatorações. Documente a evidência que sustenta qualquer interpretação causal e quais orientações ou causas comuns permanecem plausíveis.

## Tabelas e origem dos parâmetros

Para estados discretos, cada configuração $u$ dos pais tem uma linha da tabela de probabilidades condicionais (TPC). Para $r_i$ estados de $X_i$, a linha $\theta_{ik\mid u}=P(X_i=k\mid \mathrm{Pa}(i)=u)$ deve ter $\theta_{ik\mid u}\geq 0$ e $\sum_{k=1}^{r_i}\theta_{ik\mid u}=1$.

Com $q_i=\prod_{j\in \mathrm{Pa}(i)} r_j$ configurações, uma TPC irrestrita tem $(r_i-1)q_i$ parâmetros livres. Para uma raiz, $q_i=1$. Confira a ordem dos pais na chave e a ordem dos estados na linha. Uma regra determinística documentada pode gerar linhas com um único estado de probabilidade um. Quando os eventos são mutuamente exclusivos e exaustivos, uma única entrada desconhecida é o complemento das outras. Registre quando esse cálculo foi aplicado.

Para dados completos com amostragem apropriada e contagens $N_{ku}$ por estado e configuração, a frequência condicional é

$$
\widehat\theta_{ik\mid u}=\frac{N_{ku}}{\sum_j N_{ju}},
\qquad \sum_j N_{ju}>0.
$$

Com priori de Dirichlet por linha, parâmetros $\alpha_{ku}>0$ documentados e contagens completas, a posteriori da linha tem parâmetros $\alpha_{ku}+N_{ku}$. Sua média, que também fornece a probabilidade preditiva para uma observação adicional na mesma configuração, é

$$
\mathbb E[\theta_{ik\mid u}\mid D]
=\frac{\alpha_{ku}+N_{ku}}{\sum_j(\alpha_{ju}+N_{ju})}.
$$

O caso binário é a conjugação beta–binomial. Explicite como os hiperparâmetros foram escolhidos. Sem dados ou priori para uma linha, represente a lacuna. A prevalência marginal, a chance de um alarme dada uma falha e a chance de uma falha dado um alarme têm denominadores distintos. Registre a origem de cada valor e qualquer arredondamento ou ajuste aplicado para fechar uma linha.

Em um modelo contínuo, declare densidade condicional, suporte e parâmetros. Por exemplo, $Y\mid X=x\sim\mathcal N(\alpha+\beta x,\sigma^2)$ implica uma resposta com média linear e variância constante, hipóteses a justificar. Em um modelo híbrido, cada soma ou integral segue o domínio da variável eliminada. Se usar amostragem, documente semente e diagnóstico de erro adequado ao método. Se a fonte fornecer apenas faixas de valores plausíveis para parâmetros, mostre cenários completos normalizados ou derive limites sustentados pelas restrições. Identifique claramente o que cada cenário estabelece.

## Inferência e evidência

Sejam $Q$ os alvos, $E$ as variáveis observadas com valor $e$ e $H$ as demais. Para $P(E=e)>0$ e conjuntos disjuntos,

$$
P(Q=q\mid E=e)
=\frac{\displaystyle\sum_h\prod_i p(x_i\mid x_{\mathrm{Pa}(i)})}
       {\displaystyle\sum_{q'}\sum_h\prod_i p(x'_i\mid x'_{\mathrm{Pa}(i)})}.
$$

O numerador usa atribuições $(q,e,h)$ e o denominador usa $(q',e,h)$. Para um alvo já observado, a posteriori concentra a massa no valor observado. Evidência de probabilidade zero em um modelo discreto implica denominador zero e a consulta condicional fica indefinida. Para evidência contínua, o condicionamento usa densidades marginais e condicionais no ponto observado, quando as hipóteses do modelo as definem.

A eliminação de variáveis implementa a soma marginal sem expandir toda a conjunta de início. Restrinja cada fator pelos valores observados. Para cada variável oculta, multiplique os fatores que a contêm e some sobre seus estados. Substitua esses fatores pelo fator reduzido. Ao fim, multiplique os remanescentes e normalize. A ordem de eliminação muda o tamanho dos fatores intermediários, e tempo e memória podem crescer exponencialmente. Compare um caso pequeno com o cálculo direto e verifique que as massas posteriores somam um.

Uma intervenção $do(X=x)$ é definida em um modelo causal. Sob as hipóteses de que o grafo e seus fatores representam mecanismos causais e que a intervenção substitui somente o mecanismo de $X$, a conjunta dos demais nós sob a intervenção é dada pela fatoração truncada,

$$
p(x_{V\setminus\{X\}}\mid do(X=x))
=\left.\prod_{i\in V\setminus\{X\}}p(x_i\mid x_{\mathrm{Pa}(i)})\right|_{X=x}.
$$

Condicionar em $X=x$ conserva o fator de $X$ no numerador. Se a causalidade ou a identificabilidade do efeito dependerem de hipóteses ausentes, descreva essas condições e formule a consulta observacional que os dados permitem.

## Uso do motor discreto

O [arquivo Python](../assets/modelo.py) usa a biblioteca padrão do Python 3.10 ou posterior. Cada `Variavel` recebe um identificador ASCII em minúsculas, uma tupla de estados, uma tupla ordenada de pais e uma tabela. A chave da raiz é `()`. Escreva valores como inteiros, decimais ou strings racionais, por exemplo `"1/3"`. Use a forma racional se precisar de soma exatamente igual a um. A classe `RedeBayesiana` valida estrutura e TPCs, e `consultar(("alvo",), {"observacao": "estado"})` retorna uma distribuição de `Fraction` indexada por tuplas de estados dos alvos. A interface de linha de comando imprime as probabilidades como strings racionais em JSON.

O motor usa os ancestrais dos alvos e da evidência, incluindo os próprios nós, e exige as linhas das tabelas desses nós compatíveis com as observações diretas dos pais. Algumas consultas podem ser identificáveis mesmo com linhas faltantes, por exemplo, quando um estado parental sem parâmetros tem massa zero. Nesse caso, documente e derive a simplificação que estabelece a consulta. O motor verifica os parâmetros relevantes antes da eliminação.
