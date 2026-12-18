# Tempos de cobertura de discos pela formiga de Langton

## 1. Objetivo e fundamentação teórica

O estudo mede quanto de cada disco discreto a formiga visita até o fim operacional do transiente e, quando a cobertura é completa, quantos passos ela exige. O objetivo é comparar distribuições em escala finita, investigando como a distribuição das configurações iniciais afeta os resultados. A referência de Dembo et al. fornece uma escala e uma curva assintótica para comparação exploratória.

### Dinâmica e evidência bibliográfica

O estado no instante inteiro $t$ é $(X_t,d_t,B_t)$, com posição $X_t\in\mathbb Z^2$, orientação $d_t$ e conjunto de células pretas $B_t$. O eixo $x$ aponta para leste e o eixo $y$ para norte. As orientações são norte, leste, sul, oeste, codificadas de 0 a 3 em ordem horária. Com $X_0=(0,0)$ e $d_0=0$, o passo $t$ lê a cor de $X_t$, gira à direita se branca e à esquerda se preta, inverte essa cor e avança até $X_{t+1}$ na direção resultante. A literatura também usa a convenção branca-esquerda e preta-direita. Uma reflexão espacial, aplicada juntamente com a troca do sentido dos giros na regra, relaciona as duas convenções. Reflexão isolada com as cores preservadas troca a quiralidade e em geral deixa de satisfazer a regra implementada. Rotações da rede por múltiplos de $90^\circ$ e translações preservam a dinâmica quando aplicadas a todo o estado. [2–4]

Na grade branca, observam-se simetrias iniciais, seguidas de um transiente irregular e de uma faixa diagonal estreita com repetição de movimentos e deriva. A ponte clássica repete o padrão de giros em 104 passos e desloca a formiga em duas unidades em cada eixo, em módulo. A velocidade média nessa fase é $2\sqrt{2}/104=\sqrt{2}/52$ em unidades de rede por passo. A posição absoluta muda a cada período e a trilha de cores cresce. A literatura registra um início próximo de $10^4$ passos para o controle vazio, com 9.977 na convenção temporal de Boon e também na validação deste simulador. Para perturbações de uma única célula preta próxima à origem, Gajardo, Lutfalla e Rao relatam transientes principalmente entre $10^3$ e $10^5$ passos. Esses números descrevem experimentos específicos. [2–5]

A ilimitação da trajetória é um resultado matemático relatado na revisão [2] e no preprint [3]. A formação eventual de ponte para toda configuração de suporte finito é uma conjectura na literatura consultada. O aspecto irregular motiva a comparação estatística, sem estabelecer caos em sentido matemático. O modelo foi estudado em conexão com partículas em meios com espalhadores e modelos de propagação. Boon relata empiricamente um espectro do movimento no transiente da grade vazia e um pico de frequência $1/104$ na fase ordenada, além de analisar a velocidade da ponte. Esses estudos usam observáveis e, em parte, modelos diferentes dos tempos de cobertura sob inicialização de Bernoulli. A pesquisa consultada não identificou uma lei limite de cobertura para esse protocolo. [2,3,5]

### Discos, camadas e tempo de cobertura

Dembo et al. definem discos euclidianos abertos na seção 2 (p. 437) e $D_r=D(0,r)\cap\mathbb Z^2$ na seção 5 (p. 447). Para $n\ge1$, usa-se
$$
D_n=\{(x,y)\in\mathbb Z^2:x^2+y^2<n^2\},\qquad D_0=\varnothing.
$$
As camadas disjuntas $A_n=D_n\setminus D_{n-1}$ são dadas por $(n-1)^2\le x^2+y^2<n^2$. Assim, um ponto de norma inteira $k$ pertence a $A_{k+1}$. Em geral, seu índice é $\lfloor\sqrt{x^2+y^2}\rfloor+1$.

Com $V_t=\{X_0,\ldots,X_t\}$, a grandeza de interesse é $T_n=\inf\{t\ge0:D_n\subseteq V_t\}$, com $\inf\varnothing=+\infty$. Toda chegada conta como visita, inclusive a origem no instante zero. A cobertura independe das cores e da contagem de revisitas. O encaixamento dá $T_1=0$ e $T_n\le T_{n+1}$. A formiga pode sair de qualquer disco e voltar livremente.

### Referência de caminhada aleatória

O Teorema 1.4, seção 1.3 (p. 436), considera $T_n$ como o tempo para uma caminhada aleatória simples em $\mathbb Z^2$ cobrir o disco de raio $n$. Para a caminhada iniciada na origem, os incrementos são independentes e uniformes nas quatro direções cardinais. Para $t>0$,
$$
\lim_{n\to\infty}\Pr\{\log T_n\le t(\log n)^2\}=\exp(-4/t).
$$
Isso estabelece convergência **em distribuição** de $Y_n=\log T_n/(\log n)^2$ para a lei com CDF $F(t)=\exp(-4/t)$ em $t>0$ e $F(t)=0$ em $t\le0$. O resultado pertence à rede plana infinita. O Teorema 1.1 do mesmo artigo trata da cobertura no toro discreto com escala $(n\log n)^2$ para o próprio tempo. O movimento browniano tem espaço e tempo contínuos. A caminhada planar, sob reescala difusiva, converge para um browniano com covariância $I/2$ por unidade de tempo na convenção $X_{\lfloor mt\rfloor}/\sqrt m$. Multiplicar por $\sqrt2$ dá a covariância padrão $I$. A prova da seção 5 usa estimativas de excursões no reticulado e recorre também a aproximações com browniano no desenvolvimento do artigo. O mecanismo determinístico da formiga requer investigação própria. [1]

## 2. Metodologia experimental

Denote por $Q_R=([-R,R]\times[-R,R])\cap\mathbb Z^2$ o quadrado inicial. Cada uma de suas $q=(2R+1)^2$ células recebe, no modelo ideal, pintura preta com probabilidade $p$ independentemente das demais. Fora de $Q_R$ a cor inicial é branca. O quadrado torna finita a geração da configuração inicial e a representação esparsa permite movimento em toda a rede.

O número inicial de células pretas tem lei binomial, com média $qp$ e variância $qp(1-p)$. Fixar exatamente $k$ células uniformemente sem reposição é o modelo de Bernoulli condicionado a $|B_0|=k$. Esse desenho retira a variação da contagem e introduz dependência negativa entre indicadores de pintura distintos para $0<k<q$. Foi implementado apenas Bernoulli. Alterar $R$ modifica a área e a localização potencial das perturbações. Alterar $p$ modifica a densidade e a variabilidade da contagem, afetando também vizinhanças pintadas. Um único ponto alterado pode mudar a sequência de giros e, com ela, o tempo de cobertura, a duração do transiente e a detecção da ponte. A metodologia não postula monotonicidade nesses efeitos.

O gerador mestre é `std::mt19937_64`. Uma chamada por realização fornece uma semente de 64 bits a um novo gerador do mesmo tipo. A ordem de geração das células é $x$ crescente e, para cada $x$, $y$ crescente. Para cada célula compara-se o inteiro formado pelos 53 bits superiores do sorteio a $\lceil 2^{53}p\rceil$ com desigualdade estrita. Isso realiza uma probabilidade efetiva $\lceil 2^{53}p\rceil/2^{53}$ para o valor de $p$ representado em dupla precisão, com erro menor que $2^{-53}$. $p=0$ retorna a configuração vazia imediatamente e $p=1$ pinta todo o quadrado. O método fixa o mapeamento de bits sem depender do algoritmo de `std::bernoulli_distribution`. Com os mesmos bits de entrada e a implementação padrão do gerador, a ordem e o valor dos sorteios são reproduzíveis. Conversão decimal em ponto flutuante e cálculo e formatação dos logaritmos podem variar entre ambientes. A ordem interna da tabela hash jamais define passos ou sorteios.

A unidade amostral é uma realização. $R=10$ gera uma região de $21\times21$ células e $p=0{,}25$ produz densidade moderada. $M=100$ serve para uma primeira caracterização descritiva. O máximo padrão $n_{\max}=20$ inclui discos pequenos e discos mais exigentes dentro da restrição cardinal. $S=10000$ é o orçamento principal e $K=3$ exige três períodos consecutivos para reduzir a aceitação de coincidências breves com atraso de 312 passos na melhor situação. O controle $p=0$ tem uma única trajetória e deve ser reportado como tal, ainda que se repita usando sementes distintas. O mesmo princípio vale para $p=1$ com $R$ fixo.

Quando o detector confirma a primeira ocorrência, a execução para por padrão. Com `--continue`, termina no orçamento $S$ e preserva a primeira detecção. O horizonte principal é $H=\texttt{highway_start}$ se houver detecção e $H=S$ caso contrário. A análise inclui $X_H$. Se houver falha de execução ou de escrita, o programa emite erro e a saída do lote pode ficar incompleta. Os CSV de um lote interrompido precisam ser descartados ou conferidos. A calibração interna do detector usa uma trajetória vazia separada de 12.000 passos e não altera horizontes ou estados das realizações.

## 3. Estruturas de dados

| Estrutura | Conteúdo e uso | Escolha e alternativas |
|---|---|---|
| `vector<Step>` | Uma entrada por passo, com posição prévia, orientação prévia e cor lida. O índice é $t$ e o giro segue da cor. O estado final fica em variável separada. | Acesso indexado em $O(1)$, apêndice amortizado em $O(1)$ e armazenamento contíguo. Uma lista tem apêndice constante, mas a busca por índice é linear e cada nó armazena ligações e requer alocação própria. |
| `unordered_set<Point, PointHash>` | Coordenadas das células pretas atuais. Coordenada ausente indica branco. | Consulta, inserção e remoção em tempo esperado constante. O hash mistura as duas coordenadas convertidas para inteiros sem sinal, com conversão bem definida para negativos. Há custo de nós e baldes. Uma árvore `set` oferece operações logarítmicas determinísticas, tipicamente com mais ligações por nó. Ambas podem ter baixa localidade em relação a vetores. |
| Vetor denso de camadas | Uma entrada por ponto do quadrado $[-n_{\max}+1,n_{\max}-1]^2$. Zero identifica pontos fora do maior disco. | Indexação direta após teste de limites. Substitui o vetor de vetores de pontos da proposta inicial e elimina a procura pelo ponto visitado dentro de uma camada. |
| Vetor denso de primeiras visitas | A mesma indexação, com primeira chegada ou sentinela interna $-1$. | Um booleano bastaria para cobertura on-line. O instante permite reconstituir qualquer prefixo observado. Um conjunto hash de visitados economizaria memória se o disco fosse grande e pouco visitado, porém adicionaria custo de consulta e seria necessário guardar instantes para a análise retrospectiva. |
| Vetores por raio | Cardinalidade de camada e disco, saldo de células por camada, tempo de cobertura. Um escalar guarda o maior disco completo. | Atualização restrita à camada da primeira visita, com avanços cumulativos do maior disco. A grade de cores é independente e nenhuma estrutura de cobertura afeta o movimento. |

## 4. Algoritmos e correção

### Geração inicial e evolução

**Entradas:** $R,p$, semente individual e orientação inicial. **Saídas:** $B_0$ e, a cada passo, o registro prévio e o estado atualizado.

~~~text
B ← conjunto vazio
para cada célula de Q_R na ordem especificada:
    se sorteio de 53 bits < limiar de p: inserir célula em B
para cada passo t:
    ler a pertinência de X em B e anexar (X, direção, cor) ao histórico
    girar de acordo com a cor lida e inverter a pertinência de X
    mover uma unidade na nova direção
~~~

O código testa a cor e insere a célula em uma única operação de tabela hash. Quando ela já existia, remove-a. Em conjunto com a regra de orientação, isso implementa a transição definida na seção 1, inclusive quando há revisita ou coordenada negativa. O índice do registro antecede a transição. A última posição é passível de exportação mesmo em $S=0$. Inicialização em $O(q)$ esperado e passos em $O(1)$ esperado, com memória proporcional às células pretas e ao histórico.

### Geometria, primeira visita e tempos de cobertura

**Entradas:** $N=n_{\max}$ e as posições e instantes observados. **Saídas:** tabela de camadas, cardinalidades, primeiras visitas e tempos completos observados até o fim da execução.

~~~text
quadrados ← [0², 1², ..., N²]
para cada ponto do quadrado de lado 2N−1:
    d ← x²+y²
    se d < N²:
        j ← índice do menor quadrado estritamente maior que d
        gravar j no índice do ponto e somar 1 à cardinalidade da camada j
somar cardinalidades cumulativamente para obter os tamanhos dos discos
saldo ← cardinalidades das camadas
maior ← 0
para cada chegada (p,t), começando na origem com t=0:
    se p está no maior disco e sua primeira visita está ausente:
        gravar t como a primeira visita de p
        diminuir saldo[camada(p)] em 1
        enquanto maior < N e saldo[maior+1] = 0:
            aumentar maior e gravar tempo[maior] ← t
~~~

A busca binária no vetor de quadrados usa apenas comparações inteiras. O quadrado de lado $2N-1$ contém todos os pontos com norma menor que $N$. Assim, nenhuma fronteira é arredondada. O pré-cálculo compartilhado custa $O(N^2\log(N+1))$ no tempo e $O(N^2)$ no espaço.

Depois de processar $X_0$, o saldo de cada camada é exatamente $|A_n\setminus V_0|$. Se o invariante vale para $V_t$, uma revisita mantém $V_{t+1}=V_t$. Uma primeira visita interna altera uma única camada e a atualização diminui somente seu saldo. Visitas externas ao disco monitorado também preservam todos os saldos. Pela decomposição disjunta, a condição direta $D_n\subseteq V_t$ equivale à anulação de todos os saldos até $n$. Uma camada exterior pode zerar antes de uma interior. O laço só avança a partir do primeiro saldo ainda positivo, marcando todos os novos discos no instante correto inclusive quando vários se completam juntos. Como o maior raio nunca recua, os avanços somam $O(N)$ por realização, além de $O(1)$ por chegada.

Em $S$ passos há no máximo $S+1$ posições distintas. Discos com $|D_n|>S+1$ continuam na saída com suas frações observadas e a coluna de orçamento recebe zero. O limite é necessário, e a flag igual a um significa apenas que a cardinalidade não impede a cobertura. Com $S=10000$, $|D_{56}|=9841$ e $|D_{57}|=10185$. A partir do raio 57 a cobertura é combinatoriamente impossível nesse orçamento.

### Detecção e início retrospectivo da ponte

**Entradas:** histórico de cores prévias, posições e orientações, $L=104$, $K\ge2$ e assinatura de referência. **Saídas:** primeiro início estimado $h$ e instante de confirmação $d$ ou campos ausentes.

~~~text
simular separadamente 12000 passos na configuração vazia
obter palavra w de cores nos últimos 8 blocos de 104 passos
confirmar igualdade dos blocos, retorno da orientação e deriva diagonal (±2,±2)
verificar que w tem período mínimo 104 e usar w concatenada consigo mesma
para cada nova cor c[i], com i ≥ L e sem detecção anterior:
    se c[i] difere de c[i−L]: zerar contador de igualdades consecutivas
    senão: aumentar contador
    se contador = (K−1)L:
        h ← i+1 − KL
        se as L cores a partir de h formam uma fase de w
           e os blocos inicial e final retornam a orientação e derivam (±2,±2):
            gravar início h e confirmação i+1
~~~

A palavra duplicada contém todas as fases possíveis, sem impor alinhamento com múltiplos de 104. Cores determinam giros, e giros com a orientação inicial de um bloco determinam orientações e posições relativas. O retorno de orientação e a igualdade de cores implicam a mesma deriva no próximo bloco observado. Assim, conferir a geometria nos dois extremos é uma salvaguarda e não exige comparar posições absolutas ao longo de cada bloco. Todas as rotações da trajetória são compatíveis sem uma biblioteca de assinaturas rotacionadas. A busca por período mínimo na calibração procura a primeira reaparição da palavra após o primeiro caractere na palavra duplicada.

No instante $d=i+1$, já foram executados os passos de índices $0$ a $i$. As $(K-1)L$ igualdades consecutivas entre cores a distância $L$ garantem $K$ blocos idênticos no trecho $[h,d)$, com $h=d-KL$. Se existe uma cor comparável imediatamente anterior ao trecho, a comparação anterior falhou, pois o contador só é testado quando atinge o limiar pela primeira vez. Portanto $h$ é o início mais antigo compatível com a sequência observada que gerou aquela confirmação. Na mesma sequência de igualdades uma fase rejeitada continuaria incompatível com a referência. A próxima tentativa ocorre depois de um novo desacordo e de outro trecho suficientemente longo.

O detector verifica repetição finita e semelhança com a ponte clássica. Uma célula preta mais adiante na faixa, proveniente da inicialização ou da trilha anterior, pode interromper o movimento depois da confirmação. Certificar o futuro exigiria verificar a interação entre a região ainda à frente e o padrão de cores que o próprio movimento modifica. A escolha metodológica é manter um detector observacional. A ausência de confirmação pode decorrer de uma ponte recente e da insuficiência de passos para observar $K$ períodos. Padrões temporários podem produzir confirmações.

### Recuperação e exportação

**Entradas:** primeiras visitas, tempos finais, instantes do detector e parâmetros. **Saídas:** duas tabelas de resultados e trajetória opcional.

~~~text
para cada realização, gerar estado inicial com sua semente
registrar origem, executar até o limite ou a confirmação conforme as opções
escolher H como início estimado da ponte, ou último instante observado sem ponte
para cada primeira visita f existente com f ≤ H:
    somar 1 na camada correspondente
calcular somas cumulativas das contagens de camada
para cada raio, exportar tamanho, completude e tempo até H e até a parada
exportar parâmetros, sementes, horizontes e razão do encerramento
se a realização foi selecionada, exportar os passos e uma linha de estado final
~~~

Uma célula pertence a $V_H$ exatamente quando a primeira visita existe e é menor ou igual a $H$. Como as camadas são disjuntas, o prefixo da contagem por camada é a cobertura parcial do disco. Um tempo completo do histórico pertence ao transiente se e somente se $T_n\le H$. Esse filtro retém $T_n=H$ e separa mudanças que ocorreram durante a confirmação. A varredura retrospectiva custa $O(N^2)$, com $O(N)$ de armazenamento adicional. A escrita tem $O(N)$ registros por realização e $O(s+1)$ registros para a trajetória escolhida, onde $s$ é o número efetivamente executado.

## 5. Complexidade consolidada

Use $M$ para o número de realizações, $S$ para o orçamento, $s_i\le S$ para a duração da realização $i$, $R$ para o raio de inicialização, $q=(2R+1)^2$, $N=n_{\max}$, $B$ para a quantidade atual de células pretas, $B_{\max}$ para o pico de uma realização, $L=104$ e $K$ para os períodos exigidos.

| Etapa | Tempo | Espaço |
|---|---|---|
| Geometria, uma vez | $O(N^2\log(N+1))$ | $O(N^2)$ |
| Calibração, uma vez | 12.000 atualizações esperadas constantes, mais verificações de 8 blocos e busca da fase | Histórico de 12.000 passos e grade esparsa do controle |
| Inicialização da pintura | $O(q)$ esperado para $p>0$, constante para $p=0$ | $O(B)$ |
| Passo da formiga | $O(1)$ esperado amortizado para as atualizações hash, com operações lineares em $B$ em caso de colisões e raras realocações da estrutura | $O(B_{\max})$ na realização |
| Histórico | $O(s_i)$ total amortizado | $O(s_i)$ |
| Cobertura incremental | $O(s_i+N)$, além da inicialização das matrizes em $O(N^2)$ | $O(N^2)$ |
| Detector | Uma comparação por passo elegível, com busca de fase de pior caso $O(L^2)$ por candidato. No máximo $\lfloor s_i/((K-1)L)\rfloor$ candidatos | $O(L)$ além do histórico |
| Recuperação e CSV principais | $O(N^2+N)$ | $O(N)$ adicional |
| CSV de trajetória | $O(s_i+1)$ linhas da realização escolhida | Usa o histórico já armazenado |

O custo esperado total, com $L,K$ fixos, é $O(N^2\log(N+1)+M(q+N^2+S))$, além da calibração fixa, considerando o pior orçamento para cada realização. Colisões patológicas podem degradar o trabalho da tabela ao longo de uma realização para ordem de $(q+s_i)(1+B_{\max})$. Os baldes podem permanecer alocados após remoções. O limite $B_{\max}\le q+s_i$ decorre de no máximo uma nova célula preta por passo. O lote processa realizações em sequência e escreve linhas diretamente, com pico de memória da ordem de $N^2+\max_i(B_{\max,i}+s_i)$ mais o custo fixo de calibração. Nos valores padrão, a evolução e o histórico crescem com os milhares de passos e o quadrado monitorado tem 1.521 pontos. Ao aumentar $N$, a alocação e a varredura densas passam a pesar mesmo quando há pouca cobertura. Essas ordens não são medições de desempenho.

## 6. Análise estatística

### Espaço de probabilidade e estimandos

No modelo ideal toma-se um produto de $q$ Bernoulli para a configuração $B_0$. Para orientação fixa, $T_n=T_n(B_0)$, e a distribuição dos tempos é a imagem da lei inicial por essa função. A caminhada simples introduz sorteios independentes em suas transições. Para tratar as realizações da formiga como amostra independente no modelo ideal, sorteiam-se configurações independentemente sob o mesmo desenho. O simulador aproxima esse procedimento com fluxos pseudoaleatórios inicializados por sementes distintas em geral. A semente mestre fixa torna a execução reprodutível e não prova independência matemática entre fluxos. Coincidências de configuração também são possíveis sob amostragem independente, especialmente quando o quadrado é pequeno ou $p$ é extremo. Os raios de uma mesma realização compartilham a trajetória e os tempos são ordenados. A unidade para qualquer agregação ou reamostragem futura deve ser a realização.

Para interpretação, distinguem-se quatro objetos.

1. A CDF de $T_n$ para a trajetória irrestrita, que pode ter massa em $+\infty$.
2. A probabilidade operacional $\Pr(T_n\le H)$ para o protocolo, que depende do orçamento, da trajetória e do detector.
3. A lei condicional $\Pr(T_n\le u\mid T_n\le H)$, calculável entre coberturas observadas.
4. A distribuição sob horizonte fixo $S$, representada por $\Pr(T_n\le u)$ em $u\le S$ quando todas as trajetórias são executadas até $S$, e pela massa de não cobertura até $S$. Para estimá-la, use os tempos de execução completa de um lote com `--continue`.

### Resumos e estimadores por configuração e raio

Seja $m$ o número de realizações do grupo, $\delta_i=\mathbf1\{T_{n,i}\le H_i\}$ e $f_i=|D_n\cap V_{H_i}|/|D_n|$. A frequência de cobertura é $m_c=\sum_i\delta_i$. A proporção de coberturas é $m_c/m$. A distribuição de frações inclui todas as $m$ realizações. Sua média é $m^{-1}\sum_i f_i$ e a CDF empírica é $m^{-1}\sum_i \mathbf1\{f_i\le a\}$. Para tempos completos, use
$$
\widehat G_n(u)=\frac{\sum_{i:\delta_i=1}\mathbf1\{T_{n,i}\le u\}}{m_c},
\qquad
\widehat G_{Y,n}(y)=\frac{\sum_{i:\delta_i=1}\mathbf1\{Y_{n,i}\le y\}}{m_c}
\quad (n\ge2).
$$
As curvas condicionais são indefinidas se $m_c=0$. Selecionar somente sucessos elimina as trajetórias com coberturas mais demoradas que seus horizontes, inclusive coberturas eventualmente impossíveis. Isso pode favorecer tempos curtos e configurações de maior cobertura, com um efeito dependente de $H$.

Para qualquer CDF empírica $\widehat G$ com denominador positivo, use o quantil $\widehat Q(a)=\inf\{u:\widehat G(u)\ge a\}$, $0<a<1$. A mediana é $\widehat Q(0{,}5)$ e a dispersão pode ser resumida por $\widehat Q(0{,}75)-\widehat Q(0{,}25)$. Aplique o mesmo procedimento ao maior raio completamente coberto usando todos os $m$ registros de realização. Para a ponte, usando $d_i$ como indicador de detecção, a frequência é $m_d=\sum_i d_i$ e a proporção $m_d/m$. Para os inícios estimados $\widehat h_i$, a CDF empírica entre detectadas é $\sum_{i:d_i=1}\mathbf1\{\widehat h_i\le u\}/m_d$ se $m_d>0$. Esse resumo é condicional à confirmação e o atraso de $KL$ restringe os inícios detectáveis.

### Distribuição limite e restrição de observabilidade

Para $t>0$, derivar $F$ dá $f(t)=4e^{-4/t}/t^2$. Inverter $u=e^{-4/t}$ resulta em $Q(u)=-4/\log u$ para $0<u<1$ e mediana $4/\log 2\approx5{,}771$. A expansão para $t$ grande dá $1-F(t)\sim4/t$. Para uma variável $Y$ com essa CDF e $a>0$, a identidade $\mathbb E[Y^a]=a\int_0^\infty t^{a-1}\Pr(Y>t)\,dt$ exige $a<1$ para finitude. A média e o segundo momento divergem, de modo que não há variância finita. A densidade apresenta decaimento exponencial em $1/t$ próximo de zero, o que também permite momentos de ordem negativa. A comparação gráfica deve privilegiar CDFs com indicação de denominador e faixas observáveis, ou quantis em regiões com dados suficientes.

Para uma cobertura observada com $n\ge2$ vale $Y_n\le\log(H)/(\log n)^2\le\log(S)/(\log n)^2$ quando $H>0$. Com $H=0$, apenas $D_1$ pode estar completo. Estes valores para $S=10000$ ilustram a restrição usando a lei assintótica.

| Raio | Células no disco aberto | Teto de $Y_n$ | CDF limite no teto |
|---:|---:|---:|---:|
| 2 | 9 | 19,170 | 0,8117 |
| 5 | 69 | 3,556 | 0,3247 |
| 10 | 305 | 1,737 | 0,1000 |
| 20 | 1245 | 1,026 | 0,0203 |

A última coluna avalia uma curva de referência de suporte ilimitado. As probabilidades exatas da caminhada para raios finitos podem diferir substancialmente. A restrição combinatória atua pelo tamanho do disco, o orçamento limita a observação da distribuição de tempos, e o fim do transiente pode reduzir ainda mais a janela disponível.

### Censura à direita e limites empíricos

Defina $Z_i=\min(T_{n,i},H_i)$ e $\delta_i=\mathbf1\{T_{n,i}\le H_i\}$. Para $\delta_i=0$, observa-se somente $T_{n,i}>H_i$. O CSV guarda o tempo efetivo observado e deixa o campo vazio na censura, caso em que o horizonte aparece em coluna própria. A censura administrativa tem horizonte fixado pelo orçamento se não houver outra interrupção. No protocolo transiente, detectar a ponte e retroagir a $H$ depende da geometria da mesma trajetória que determina a cobertura. A censura pode ser informativa.

Para a CDF empírica latente do lote em qualquer instante inteiro $u\ge0$, os limites compatíveis com os registros são
$$
\widehat F_{\rm inf}(u)=m^{-1}\sum_i \delta_i\mathbf1\{Z_i\le u\},
\qquad
\widehat F_{\rm sup}(u)=\widehat F_{\rm inf}(u)+m^{-1}\sum_i(1-\delta_i)\mathbf1\{H_i<u\}.
$$
O primeiro conta apenas coberturas confirmadas até $u$. O segundo inclui todos os censurados cujo menor tempo ainda possível, $H_i+1$, cabe até $u$. Um censurado exatamente em $u$ não entra no limite superior naquele instante. Esses limites refletem a informação de censura e podem ser largos. Restrições estruturais conhecidas podem estreitá-los. Não representam intervalos de confiança amostrais. Para $n\ge2$, pode-se aplicar a monotonicidade da transformação e avaliar os limites em $u=\lfloor\exp(y(\log n)^2)\rfloor$. Quantis irrestritos podem ser delimitados pela inversão das duas curvas e podem não ter limite superior finito. A aplicação de Kaplan–Meier exigiria justificação da censura independente e está fora do protocolo proposto.

### Protocolo comparativo

Para cada par $(R,p)$, trace proporção de cobertura e quantis das frações ao longo de $n$, mostre distribuições do maior raio e tabule detecções e inícios confirmados. Use curvas empíricas por raio, acompanhadas da proporção de cobertura e dos limites de censura. Sobreponha a curva de Dembo et al. às curvas em escala $Y_n$, indicando a janela do orçamento. A CDF condicional tem interpretação própria e pode chegar artificialmente a 1 em um teto baixo.

Em uma etapa futura, simule incrementos equiprováveis e independentes nas quatro direções para caminhadas da origem. Use o mesmo $D_n$, registro da origem e horizonte fixo $S$. Para a formiga nesse contraste, execute com `--continue` e compare as colunas de execução completa às medidas equivalentes da caminhada. Trate a análise primária transiente em separado, pois a caminhada simples carece de um detector homólogo. O código entregue calcula contagens, indicadores, frações, tempos e normalização por linha. Os estimadores agregados, gráficos e caminhadas aleatórias ficam para análise posterior.

## 7. Limitações metodológicas

O orçamento de 10.000 passos restringe fortemente a cobertura de discos maiores e pode cortar até o controle nas primeiras iterações da ponte. O início estimado é retroativo quando detectável. Em outros casos, o intervalo analisado pode incluir os primeiros passos de uma ponte sem confirmação. Mesmo quando o detector confirma, uma perturbação futura pode interromper a periodicidade observada. A estimativa mede o primeiro trecho confirmado por este protocolo, com atraso sensível a $K$.

Os tempos dependem da distribuição inicial, e escolher realizações com sucesso muda a composição da amostra. Incluir diferentes raios da mesma realização como se fossem independentes geraria pseudorreplicação. Há censura dependente da trajetória e a análise de um trecho finito com pequenos raios não estabelece convergência assintótica. Semelhanças gráficas entre a dinâmica determinística e a caminhada de incrementos independentes devem ser interpretadas como observações na escala e no desenho utilizados.

## 8. Verificação e validação computacional

Compilação e execução realizadas em Linux com GCC 14.2.0, `-std=c++17 -O2 -Wall -Wextra -Wpedantic`. Os testes de unidade foram executados também com AddressSanitizer e UndefinedBehaviorSanitizer, com detecção de vazamentos desativada porque o ambiente com rastreamento de processos não a suporta. Os testes auxiliares foram realizados em arquivos de verificação locais. A entrega do simulador permanece em uma unidade de compilação.

| Verificação executada | Resultado |
|---|---|
| Conferência manual e verificação por script dos primeiros cinco passos em branco | Posições $(0,0),(1,0),(1,-1),(0,-1),(0,0),(-1,0)$. Direções $0,1,2,3,0,3$. A cor lida é branca nos quatro primeiros passos e preta no quinto. A trajetória exportada confirmou as cores em revisitas, os giros e o movimento. |
| Discos e camadas para $n=1,\ldots,6$ | Discos $(1,9,25,45,69,109)$ e camadas $(1,8,16,20,24,40)$. Os pontos $(\pm1,0)$ pertencem à camada 2 e $(3,-4)$ pertence à camada 6. |
| Unidade de cobertura sob sequência sintética de chegadas | $T_1=0$. A camada 3 ficou completa enquanto ainda faltava a célula $(1,1)$ da camada 2. Uma revisita preservou o saldo. Antes da última chegada havia 8 de 9 e 24 de 25 células visitadas. A chegada no instante 4 completou $T_2=T_3=4$ e a consulta retrospectiva ao instante 3 manteve os totais parciais. |
| Verificação direta por Python, enumerando cada disco e removendo pontos visitados | Em cinco trajetórias exportadas, coincidência de cardinalidades, frações em $H$, tempos finais, tempos transientes, censura, indicador combinatório e normalização. A monotonicidade dos tempos foi confirmada. Testados o controle vazio até 10.000 e 12.000 passos, a opção de continuar, o orçamento zero e a primeira realização da demonstração. |
| Ponte em grade inicialmente vazia, com $S=12000$ e $K=3$ | Início estimado 9.977, confirmação e parada 10.289. Confirmados o deslocamento de módulo 2 em cada eixo por período e o padrão relativo. Com `--continue` a execução atingiu 12.000. Com $S=10000$ não houve confirmação. |
| Fases e rejeições pelo detector | Cada uma das 104 fases foi testada em uma janela de três períodos do controle. Todas confirmaram em 312, com início no índice local zero. Rejeitados o trecho irregular de 700 passos da grade vazia e uma sequência sintética constante de cores. |
| Diferença entre cobertura transiente e cobertura posterior | O teste sintético de chegadas confirmou $T_2=T_3=4$ ao fim e cobertura parcial no horizonte anterior $H=3$. Entre as 1.000 realizações de uma busca auxiliar com parâmetros padrão, não apareceu uma cobertura de disco concluída apenas durante a janela de confirmação. |
| Censura, orçamento e valores ausentes em $S=0$ | Apenas $T_1=0$ observado. Demais discos no teste com $N=6$ aparecem com censura em 0, tempo de cobertura vazio e impossibilidade combinatória. Não há normalização para o raio 1. |
| Reprodutibilidade e CSV | Nova execução da demonstração produziu os três CSV idênticos byte a byte. Semear diretamente com a semente individual reproduziu a trajetória e os registros de cobertura da primeira realização. Foram confirmadas 20 linhas de realização, 400 pares distintos de realização e raio e chaves correspondentes. |
| Entradas inválidas e abertura | Rejeitados $R$ negativo, $p$ NaN, $M=0$, raio zero, orçamento negativo, um período, semente superior ao máximo de 64 bits e saída indicada por caminho de arquivo comum. |

A igualdade das trajetórias reproduzidas e da contagem preta inicial verifica a reprodutibilidade observável da inicialização. Por inspeção, o preenchimento célula a célula usa somente os sorteios e a ordem fixa. Os testes cobriram o compilador acima. Não foi feita comparação binária entre bibliotecas padrão, teste de esgotamento de disco ou certificação de periodicidade indefinida.

## 9. Manual de utilização

Requisitos de execução são um compilador C++17 e a biblioteca padrão, com suporte a `std::filesystem` e `std::from_chars` para inteiros. Compile, por exemplo, com GCC recente. Execute o programa e digite uma única linha de opções na entrada padrão, ou envie essa linha por um pipe. Uma linha vazia ou entrada encerrada sem dados seleciona os valores padrão. Use aspas duplas para valores com espaços, como `--out "meus resultados"`.

~~~bash
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic main.cpp -o simulador
echo '--help' | ./simulador
echo '--M 20 --out demo --trajectory 1' | ./simulador
echo '--M 1 --p 0 --max-steps 12000 --out controle --trajectory 1' | ./simulador
echo '--M 100 --R 15 --p 0.5 --continue --out orcamento_fixo' | ./simulador
~~~

| Opção | Padrão | Tipo e efeito |
|---|---:|---|
| `--R` | 10 | Inteiro de 0 a 2000, raio inicial do quadrado. |
| `--p` | 0.25 | Real finito de 0 a 1, use ponto decimal. |
| `--M` | 100 | Inteiro de 1 a $2^{63}-2$, número de realizações. |
| `--seed` | 42 | Inteiro sem sinal de 64 bits, semente mestre salvo com `--single-seed`. |
| `--n-max` | 20 | Inteiro de 1 a 2000, maior raio monitorado. |
| `--max-steps` | 10000 | Inteiro de 0 a 10000000, orçamento por realização. |
| `--highway-periods` | 3 | Inteiro entre 2 e $\lfloor(2^{63}-1)/104\rfloor$. Se $104K>S$, a execução informa a impossibilidade de confirmação. |
| `--trajectory` | 0 | Inteiro de 0 a $M$. Zero desativa, 1 a $M$ seleciona a realização. |
| `--out` | `.` | Diretório de saída, criado se necessário. Arquivos homônimos de saída são sobrescritos quando abertos. |
| `--continue` | Ausente | Executa até o orçamento mesmo após confirmar a ponte. |
| `--single-seed` | Ausente | Com `--M 1`, interpreta `--seed` como semente individual. |

Os tetos de $R,N,S$ são escolhas da implementação para limitar alocações e manter folga aritmética. Valores altos ainda podem exigir muita memória. Coordenadas, tempos, contagens e cálculos de quadrados usam inteiros de 64 bits. A validação de $K$ protege a multiplicação do período e a indexação só ocorre após confirmar que o bloco existe. O processo retorna status diferente de zero em caso de erro reportado. Use diretórios próprios para lotes diferentes, inclusive para evitar confundir trajetórias opcionais de execuções anteriores.

### Dicionário de dados

Formato CSV com cabeçalho, vírgula como separador, ponto decimal e booleanos registrados como 0 ou 1. Campos numéricos vazios representam dados ausentes ou não aplicáveis. `simulation_id` é local ao lote, inteiro consecutivo a partir de 1.

| Campo de `realizacoes.csv` | Tipo | Interpretação |
|---|---|---|
| `simulation_id` | Inteiro | Chave da realização. |
| `seed` | Inteiro sem sinal de 64 bits | Semente efetivamente entregue ao gerador da realização. |
| `master_seed` | Inteiro sem sinal de 64 bits | Valor de `--seed`. Em modo individual coincide com `seed`. |
| `initial_region_radius` | Inteiro | Raio $R$ do quadrado inicial. |
| `initial_black_probability` | Real | Valor $p$ processado pelo simulador. |
| `initial_black_count` | Inteiro | Número de células pretas no instante zero. |
| `n_max`, `max_steps`, `highway_periods` | Inteiros | Maior raio, orçamento e número de períodos exigidos. |
| `stop_on_detection` | Booleano | Indica parada ao confirmar o padrão. |
| `steps_executed` | Inteiro | Número de passos executados e índice do estado final. |
| `highway_detected` | Booleano | Primeira confirmação observada. |
| `highway_start`, `highway_detection_time` | Inteiros opcionais | Início retrospectivo e instante de confirmação, ambos vazios se não houver confirmação. |
| `transient_end` | Inteiro | Horizonte $H$ inclusivo. |
| `termination_reason` | Texto | `highway_detected` quando o detector causou a parada, inclusive se confirmar no último passo do orçamento. `step_limit` quando a execução segue até o limite sem parar pelo detector. |
| `max_covered_radius_transient`, `max_covered_radius_executed` | Inteiros | Maiores raios monitorados completamente visitados, respectivamente em $H$ e no último instante executado. |

| Campo de `tempos_cobertura.csv` | Tipo | Interpretação |
|---|---|---|
| `simulation_id`, `radius` | Inteiros | Chave composta, com índice da realização e raio $n$. |
| `disk_size` | Inteiro | $|D_n|$. |
| `cover_time` | Inteiro opcional | $T_n$ observado até $H$ inclusive. |
| `coverage_observed` | Booleano | Indicador $\delta_n$. |
| `normalized_log_cover_time` | Real opcional | $\log(T_n)/(\log n)^2$ somente com cobertura transiente e $n\ge2$. |
| `censoring_time` | Inteiro opcional | $H$ quando $\delta_n=0$ e vazio quando a cobertura foi observada. |
| `visited_cells_transient` | Inteiro | $|D_n\cap V_H|$. |
| `coverage_fraction_transient` | Real | `visited_cells_transient` dividido por `disk_size`. |
| `cover_time_executed` | Inteiro opcional | $T_n$ observado até o último instante efetivamente executado. |
| `coverage_observed_executed` | Booleano | Indica prazo de cobertura atingido durante a execução total. |
| `coverage_possible_within_budget` | Booleano | Indica o cumprimento da condição necessária $|D_n|\le S+1$. |
| `termination_reason` | Texto | Motivo da parada da realização, repetido para facilitar importação. |

Em `tempos_cobertura.csv`, associe `highway_detected` e `transient_end` de `realizacoes.csv` para distinguir censura no início estimado da ponte de censura pelo orçamento, inclusive quando `--continue` estiver ativo. A impossibilidade combinatória é um atributo independente da razão de término.

| Campo de `trajetoria.csv` | Tipo | Interpretação |
|---|---|---|
| `simulation_id`, `t` | Inteiros | Chave da realização e índice do estado inicial de cada passo. |
| `x`, `y`, `heading` | Inteiros | Coordenadas e orientação do estado em $t$, antes do giro. Norte 0, leste 1, sul 2, oeste 3. |
| `black_before` | Booleano opcional | Cor lida na célula, antes da inversão. |
| `turn` | Texto opcional | `L` para esquerda, `R` para direita. |

A última linha da trajetória representa $X_s,d_s$, onde $s$ é o número de passos executados. Nessa linha a cor e o giro são vazios, pois nenhuma transição foi executada a partir desse estado. As posições e cores lidas ao longo dos passos permitem verificar a periodicidade observada. Para reconstruir toda a rede em um instante, gere novamente a configuração inicial e aplique as inversões em ordem.

### Demonstração e reprodução

Os CSV entregues foram gerados com `--M 20 --out demo --trajectory 1`, portanto com $R=10$, $p=0{,}25$, semente mestre 42, $N=20$, $S=10000$, três períodos e parada por detecção. A execução contém 20 realizações, 400 linhas de cobertura, uma trajetória selecionada e 16 confirmações de ponte. Esses dados servem para exercitar a importação, inclusive a presença de censuras e os dois motivos de encerramento.

Reproduza o lote com os mesmos parâmetros, ordem e semente mestre. Para reproduzir apenas a primeira realização pela semente gravada, use `echo '--M 1 --single-seed --seed 13930160852258120406 --out repeticao --trajectory 1' | ./simulador`. Para outras realizações, transcreva os parâmetros e a semente da linha correspondente. Os IDs do novo lote recomeçam em 1. Em Python com pandas, importe `realizacoes.csv` com `dtype={"seed":"string","master_seed":"string"}`, importe a tabela de cobertura e faça a junção por `simulation_id` com `validate="many_to_one"`. Em R, leia as colunas de semente com `colClasses` definidas como `"character"` para que valores de 64 bits não percam precisão. Em ambos os ambientes, preserve os campos vazios como ausentes.

## 10. Referências consultadas

1. Dembo, A.; Peres, Y.; Rosen, J.; Zeitouni, O. (2004). *Cover times for Brownian motion and random walks in two dimensions*. **Annals of Mathematics**, 160(2), 433–464. Teorema 1.4 e §§ 2 e 5 consultados na versão publicada. [PDF oficial](https://annals.math.princeton.edu/wp-content/uploads/annals-v160-n2-p02.pdf)
2. Moreira, A.; Gajardo, A.; Goles, E. (2001). *Dynamical Behavior and Complexity of Langton’s Ant*. **Complexity**, 6(4), 45–50. Revisão da dinâmica, da conexão com espalhadores e do resultado de ilimitação. [PDF dos autores](https://www.dim.uchile.cl/~anmoreir/oficial/langton_compx.pdf)
3. Gajardo, A.; Lutfalla, V. H.; Rao, M. (2024). *Ants on the highway*. Preprint CI²MA 2024-22. Introdução e seção 2 para geometria, regra, variação do transiente e conjectura. [Preprint](https://ci2ma.udec.cl/pdf/pre-publicaciones2/2024/pp24-22.pdf)
4. Weisstein, E. W. *Langton’s Ant*. **MathWorld**, Wolfram Research. Convenção de cores refletida e deslocamento da ponte. [Verbete](https://mathworld.wolfram.com/LangtonsAnt.html)
5. Boon, J.-P. (2022). *Langton’s Ant as an Elementary Turing Machine*. Capítulo, DOI 10.1007/978-3-031-04458-8_7. Manuscrito público consultado para início da ponte, velocidade e análise espectral. [Texto do autor](https://www.researchgate.net/publication/355887437_Langton%27s_ant_as_an_elementary_Turing_machine) · [DOI](https://doi.org/10.1007/978-3-031-04458-8_7)
