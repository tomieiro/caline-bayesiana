#!/usr/bin/env python3
"""Rede bayesiana discreta com eliminação de variáveis e probabilidades racionais."""

import argparse
import json
from collections import defaultdict
from dataclasses import dataclass, field
from fractions import Fraction
from graphlib import CycleError, TopologicalSorter
from itertools import product
from math import prod
import re


Probabilidade = int | float | str | Fraction


@dataclass(frozen=True)
class Variavel:
    id: str
    estados: tuple[str, ...]
    pais: tuple[str, ...] = ()
    # Chaves em ordem de pais. Valores em ordem de estados. Raízes usam ().
    tabela: dict[tuple[str, ...], tuple[Probabilidade, ...]] = field(default_factory=dict)


@dataclass(frozen=True)
class _Fator:
    escopo: tuple[str, ...]
    valores: dict[tuple[str, ...], Fraction]

    def multiplicar(self, outro):
        comuns = [(self.escopo.index(v), j) for j, v in enumerate(outro.escopo)
                  if v in self.escopo]
        novos = [j for j, v in enumerate(outro.escopo) if v not in self.escopo]
        indice = defaultdict(list)
        for estados, peso in outro.valores.items():
            chave = tuple(estados[j] for _, j in comuns)
            cauda = tuple(estados[j] for j in novos)
            indice[chave].append((cauda, peso))

        valores = {}
        for estados, peso in self.valores.items():
            chave = tuple(estados[i] for i, _ in comuns)
            for cauda, outro_peso in indice.get(chave, ()):
                valores[estados + cauda] = peso * outro_peso
        return _Fator(self.escopo + tuple(outro.escopo[j] for j in novos), valores)

    def somar(self, variavel):
        i = self.escopo.index(variavel)
        valores = defaultdict(Fraction)
        for estados, peso in self.valores.items():
            valores[estados[:i] + estados[i + 1:]] += peso
        return _Fator(self.escopo[:i] + self.escopo[i + 1:], dict(valores))


def _produto(fatores):
    total = _Fator((), {(): Fraction(1)})
    for fator in fatores:
        total = total.multiplicar(fator)
    return total


class RedeBayesiana:
    def __init__(self, variaveis):
        self._variaveis = {}
        for v in variaveis:
            if not re.fullmatch(r"[a-z][a-z0-9_]*", v.id):
                raise ValueError(f"Identificador inválido: {v.id!r}.")
            if v.id in self._variaveis:
                raise ValueError(f"Variável repetida: {v.id}.")
            if (not v.estados or any(not isinstance(e, str) or not e for e in v.estados)
                    or len(set(v.estados)) != len(v.estados)):
                raise ValueError(f"Use estados textuais, distintos e não vazios em {v.id}.")
            if len(set(v.pais)) != len(v.pais):
                raise ValueError(f"Pais repetidos em {v.id}.")
            self._variaveis[v.id] = v
        if not self._variaveis:
            raise ValueError("Declare ao menos uma variável.")

        grafo = {v.id: v.pais for v in self._variaveis.values()}
        for v, pais in grafo.items():
            for pai in pais:
                if pai not in grafo:
                    raise ValueError(f"Pai desconhecido {pai!r} em {v}.")
        try:
            self._ordem = tuple(TopologicalSorter(grafo).static_order())
        except CycleError as erro:
            raise ValueError("O grafo contém um ciclo dirigido.") from erro

        self._tabelas = {}
        for v in self._variaveis.values():
            tabela = {}
            for chave, linha in v.tabela.items():
                if not isinstance(chave, tuple) or len(chave) != len(v.pais) or any(
                    estado not in self._variaveis[pai].estados
                    for pai, estado in zip(v.pais, chave)
                ):
                    raise ValueError(f"Configuração dos pais inválida em {v.id}: {chave!r}.")
                if not isinstance(linha, tuple) or any(
                    isinstance(p, bool) or not isinstance(p, (int, float, str, Fraction))
                    for p in linha
                ):
                    raise ValueError(f"Probabilidade inválida em {v.id}{chave}.")
                try:
                    probabilidades = tuple(Fraction(str(p)) for p in linha)
                except (ValueError, ZeroDivisionError) as erro:
                    raise ValueError(f"Probabilidade inválida em {v.id}{chave}.") from erro
                if (len(probabilidades) != len(v.estados)
                        or any(p < 0 for p in probabilidades)
                        or sum(probabilidades) != 1):
                    raise ValueError(f"Linha inválida em {v.id}{chave}. Confira estados e soma 1.")
                tabela[chave] = probabilidades
            self._tabelas[v.id] = tabela

    def descrever(self):
        """Retorna a estrutura e o número de linhas ainda sem parâmetros."""
        return {
            "variaveis": [
                {"id": v.id, "estados": v.estados, "pais": v.pais,
                 "linhas_faltantes": prod(len(self._variaveis[p].estados) for p in v.pais)
                 - len(self._tabelas[v.id])}
                for v in (self._variaveis[nome] for nome in self._ordem)
            ]
        }

    def consultar(self, alvos, evidencia=None):
        """Retorna {tupla_de_estados_na_ordem_dos_alvos: Fraction} para os alvos."""
        alvos = tuple(alvos)
        if not alvos or len(set(alvos)) != len(alvos):
            raise ValueError("Informe ao menos um alvo e use alvos distintos.")
        evidencia = {} if evidencia is None else dict(evidencia)
        relevantes = set(alvos) | set(evidencia)
        for nome in sorted(relevantes):
            if nome not in self._variaveis:
                raise ValueError(f"Variável desconhecida: {nome!r}.")
        for nome, estado in evidencia.items():
            if estado not in self._variaveis[nome].estados:
                raise ValueError(f"Estado desconhecido para {nome}: {estado!r}.")

        for nome in reversed(self._ordem):
            if nome in relevantes:
                relevantes.update(self._variaveis[nome].pais)
        fatores = [self._condicionar(self._variaveis[nome], evidencia)
                   for nome in self._ordem if nome in relevantes]
        ocultas = relevantes - set(alvos) - set(evidencia)
        while ocultas:
            # Prefira a menor tabela pelo produto das cardinalidades no escopo.
            grupos = {nome: [f for f in fatores if nome in f.escopo] for nome in ocultas}
            custos = {
                nome: prod(len(self._variaveis[v].estados)
                           for v in {v for f in grupo for v in f.escopo})
                for nome, grupo in grupos.items()
            }
            nome = min(ocultas, key=lambda v: (custos[v], v))
            fatores = [f for f in fatores if nome not in f.escopo]
            fatores.append(_produto(grupos[nome]).somar(nome))
            ocultas.remove(nome)

        final = _produto(fatores)
        massa = sum(final.valores.values())
        if not massa:
            raise ValueError("A evidência tem probabilidade zero no modelo.")
        posicoes = [alvos.index(nome) for nome in final.escopo]
        observados = [(i, evidencia[nome]) for i, nome in enumerate(alvos) if nome in evidencia]
        posterior = {}
        for estados in product(*(self._variaveis[nome].estados for nome in alvos)):
            peso = Fraction(0)
            if all(estados[i] == estado for i, estado in observados):
                chave = tuple(estados[i] for i in posicoes)
                peso = final.valores.get(chave, Fraction(0))
            posterior[estados] = peso / massa
        return posterior

    def _condicionar(self, variavel, evidencia):
        tabela = self._tabelas[variavel.id]
        escopo = tuple(nome for nome in (*variavel.pais, variavel.id) if nome not in evidencia)
        dominios = [((evidencia[pai],) if pai in evidencia else self._variaveis[pai].estados)
                    for pai in variavel.pais]
        valores = {}
        for estados_pais in product(*dominios):
            if estados_pais not in tabela:
                contexto = dict(zip(variavel.pais, estados_pais))
                raise ValueError(f"Faltam parâmetros em {variavel.id} para pais {contexto}.")
            estados = dict(zip(variavel.pais, estados_pais))
            for estado, peso in zip(variavel.estados, tabela[estados_pais]):
                if peso and evidencia.get(variavel.id, estado) == estado:
                    estados[variavel.id] = estado
                    valores[tuple(estados[nome] for nome in escopo)] = peso
        return _Fator(escopo, valores)


# Cenário fictício. Substitua esta declaração ao modelar outro texto.
VARIAVEIS = (
    Variavel("falha", ("sim", "nao"), tabela={(): ("1/10", "9/10")}),
    Variavel("alarme", ("sim", "nao"), ("falha",), {
        ("sim",): ("4/5", "1/5"),
        ("nao",): ("1/20", "19/20"),
    }),
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alvos", nargs="*", help="Variáveis-alvo. Sem alvos, mostra a estrutura.")
    parser.add_argument("-e", "--evidencia", action="append", default=[], metavar="VAR=ESTADO",
                        help="Observação. Repita a opção para observar várias variáveis.")
    argumentos = parser.parse_args()
    evidencia = {}
    for item in argumentos.evidencia:
        nome, separador, estado = item.partition("=")
        if not separador or not nome or not estado or nome in evidencia:
            parser.error(f"Evidência inválida ou repetida: {item!r}. Use VAR=ESTADO.")
        evidencia[nome] = estado
    if evidencia and not argumentos.alvos:
        parser.error("Informe ao menos um alvo para usar evidência.")

    try:
        rede = RedeBayesiana(VARIAVEIS)
        if argumentos.alvos:
            distribuicao = rede.consultar(argumentos.alvos, evidencia)
            resultado = {"alvos": argumentos.alvos, "evidencia": evidencia, "posterior": [
                {"estados": dict(zip(argumentos.alvos, estados)), "probabilidade": str(peso)}
                for estados, peso in distribuicao.items()
            ]}
        else:
            resultado = rede.descrever()
    except ValueError as erro:
        parser.error(str(erro))
    print(json.dumps(resultado, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
