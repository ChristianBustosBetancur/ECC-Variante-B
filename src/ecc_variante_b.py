#!/usr/bin/env python3
"""Reproduccion educativa de ECC Variante B: curvas pequenas y ataque ECDLP.

Reconstruido del PDF exportado del Colab del equipo. Requiere PARI/GP (gp).
No utiliza el logaritmo discreto incorporado en PARI/GP para resolver ataques.
"""
from __future__ import annotations

import argparse
import ast
import csv
import math
import random
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter
from typing import Optional

BITS = (24, 32, 40)
JUMPS = 8
MAX_ATTEMPTS = 12
Point = Optional[tuple[int, int]]


def gp_eval(code: str):
    """Ejecuta instrucciones de PARI/GP y analiza su unica salida Python."""
    if shutil.which('gp') is None:
        raise RuntimeError("No se encontro PARI/GP ('gp'). Consulta el README para instalarlo.")
    program = '{\n' + code.strip() + '\n}\n'
    result = subprocess.run(
        ['gp', '-q', '-f'], input=program, text=True,
        capture_output=True, check=True, timeout=180,
    )
    if result.stderr.strip():
        raise RuntimeError(result.stderr)
    lines = [s.strip() for s in result.stdout.splitlines() if s.strip()]
    if len(lines) != 1:
        raise RuntimeError(f'Salida inesperada de GP: {result.stdout!r}')
    return ast.literal_eval(lines[0])


@dataclass(frozen=True)
class Curve:
    p: int
    a: int
    b: int

    def on_curve(self, P: Point) -> bool:
        return P is None or (P[1]**2 - P[0]**3 - self.a*P[0] - self.b) % self.p == 0

    def add(self, P: Point, Q: Point) -> Point:
        """Suma de puntos en E(F_p); None representa el neutro O."""
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        p = self.p
        if x1 == x2 and (y1 + y2) % p == 0:
            return None
        if P == Q:
            slope = ((3*x1*x1 + self.a) * pow((2*y1) % p, -1, p)) % p
        else:
            slope = ((y2-y1) * pow((x2-x1) % p, -1, p)) % p
        x3 = (slope*slope - x1-x2) % p
        return x3, (slope*(x1-x3)-y1) % p

    def mul(self, P: Point, scalar: int) -> Point:
        """Multiplicacion escalar mediante doble-y-suma."""
        if scalar < 0:
            return None if P is None else self.mul((P[0], (-P[1]) % self.p), -scalar)
        R = None
        while scalar:
            if scalar & 1:
                R = self.add(R, P)
            P = self.add(P, P)
            scalar >>= 1
        return R


@dataclass(frozen=True)
class Instance:
    bits: int
    curve: Curve
    N: int
    n: int
    h: int
    P: tuple[int, int]


def generate_curve(bits: int) -> Instance:
    """Busca con PARI/GP E/F_p, #E=N=2n (n primo), y P de orden n.

    p, a y b se buscan deterministicamente. Solo el punto P se selecciona
    pseudoaleatoriamente, con una semilla fija por tamano.
    """
    if bits not in BITS:
        raise ValueError('Se esperan tamanos de 24, 32 o 40 bits')
    code = f'''
p=nextprime(2^({bits}-1)+2026);
if(p>=2^{bits} || !isprime(p),error("p invalido"));
A=p-3; B=0; N=0;
for(c=1,10000,
  if((4*A^3+27*c^2)%p,
    E=ellinit([A,c],p); t=ellcard(E);
    if(t%2==0 && t!=p && t!=p+1 && isprime(t/2),B=c;N=t;break)
  )
);
if(!B,error("No se encontro curva adecuada"));
n=N/2; h=N/n;
if((N-p-1)^2>4*p,error("Falla cota de Hasse"));
setrand(42000+{bits});
P=[0]; while(P==[0],P=ellmul(E,random(E),h));
if(!ellisoncurve(E,P)||ellmul(E,P,n)!=[0]||ellorder(E,P)!=n,error("P incorrecto"));
print([p,A,B,N,n,h,lift(P)]);
'''
    p, a, b, N, n, h, coords = gp_eval(code)
    C = Curve(p, a, b)
    P = tuple(coords)
    assert p.bit_length() == bits
    assert (4*a**3+27*b**2) % p != 0
    assert C.on_curve(P) and C.mul(P, n) is None
    assert N == h*n and h == 2 and abs(N-(p+1)) <= 2*math.isqrt(p)+1
    return Instance(bits, C, N, n, h, P)


def rho(curve: Curve, P: tuple[int,int], Q: tuple[int,int], n: int,
        seed: int, details: Optional[dict] = None):
    """Pollard rho para Q=kP, con 8 saltos y Floyd.

    Retorna (k, rondas, intentos, colisiones_no_utiles).
    Una semilla dada reproduce los saltos y las elecciones, no el tiempo de CPU.
    """
    rng = random.Random(seed)
    limit = 10 * (math.isqrt(n-1) + 1)
    total_rounds, degenerate = 0, 0
    for attempt in range(1, MAX_ATTEMPTS + 1):
        jumps = []
        for _ in range(JUMPS):
            while True:
                u, v = rng.randrange(n), rng.randrange(n)
                delta = curve.add(curve.mul(P, u), curve.mul(Q, v))
                if delta is not None:
                    jumps.append((delta, u, v))
                    break
        alpha, beta = rng.randrange(n), rng.randrange(n)
        initial = (curve.add(curve.mul(P, alpha), curve.mul(Q, beta)), alpha, beta)
        tortoise = hare = initial

        def step(state):
            R, a, b = state
            index = 0 if R is None else R[0] % JUMPS
            delta, u, v = jumps[index]
            return curve.add(R, delta), (a+u) % n, (b+v) % n

        for j in range(1, limit+1):
            tortoise = step(tortoise)
            hare = step(step(hare))
            if details is not None and attempt == 1 and j <= 4:
                details.setdefault('rondas_iniciales', []).append({
                    'ronda': j, 'tortuga': tortoise[0], 'liebre': hare[0]})
            if tortoise[0] == hare[0]:
                total_rounds += j
                numerator = (tortoise[1] - hare[1]) % n
                denominator = (hare[2] - tortoise[2]) % n
                if denominator == 0:
                    degenerate += 1
                    break
                k = (numerator * pow(denominator, -1, n)) % n
                if curve.mul(P, k) != Q:
                    raise ArithmeticError('La colision no produjo un k valido')
                if details is not None:
                    details['colision'] = dict(R=tortoise[0],
                        alfa_t=tortoise[1], beta_t=tortoise[2],
                        alfa_l=hare[1], beta_l=hare[2],
                        numerador=numerator, denominador=denominator,
                        k=k, intento=attempt)
                return k, total_rounds, attempt, degenerate
        else:
            total_rounds += limit
    raise RuntimeError(f'Pollard rho agoto {MAX_ATTEMPTS} intentos')


def verify_gp_point(instance: Instance, Q: tuple[int,int], k: int) -> bool:
    C, P = instance.curve, instance.P
    output = gp_eval(f'E=ellinit([{C.a},{C.b}],{C.p}); print(lift(ellmul(E,{list(P)},{k})));')
    return tuple(output) == Q


def write_csv(path: Path, rows: list[dict]):
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run_experiments(instances: dict[int, Instance], repeats: int = 5,
                    verbose: bool = True) -> list[dict]:
    results = []
    for bits, inst in instances.items():
        C, P, n = inst.curve, inst.P, inst.n
        for rep in range(1, repeats+1):
            secret = random.Random(bits*1000+rep).randrange(1, n)
            Q = C.mul(P, secret)
            start = perf_counter()
            recovered, rounds, attempts, degenerate = rho(C,P,Q,n,seed=bits*2000+rep)
            elapsed = perf_counter()-start
            ok = recovered == secret and C.mul(P,recovered) == Q and verify_gp_point(inst,Q,recovered)
            if not ok:
                raise AssertionError('Secreto recuperado incorrecto')
            results.append(dict(bits=bits,p=C.p,a=C.a,b=C.b,N=inst.N,n=n,h=inst.h,
                Px=P[0],Py=P[1],Qx=Q[0],Qy=Q[1],rep=rep,
                k_control=secret,k_recuperado=recovered,seed=bits*2000+rep,
                rondas=rounds,pasos=rounds*3,intentos=attempts,
                colisiones_degeneradas=degenerate,segundos=elapsed,verificado_pari=True))
            if verbose:
                print(f'{bits} bits | ensayo {rep}/{repeats} | {elapsed:.4f} s | '
                    f'k correcto={ok} | intentos={attempts}', flush=True)
    return results


def display_demo(inst: Instance):
    """Demostracion con 24 bits y k=1337 (sin dar el secreto al ataque)."""
    if inst.bits != 24:
        return
    k_control = 1337
    C, P, n = inst.curve, inst.P, inst.n
    Q = C.mul(P, k_control)
    R = C.add(C.mul(P,2), C.mul(Q,3))
    details = {}
    print('\n--- Demostracion de 24 bits ---')
    print(f'P={P}; Q={Q}; R=2P+3Q={R}; x(R) mod 8={R[0]%8}')
    found, rounds, attempts, degenerate = rho(C,P,Q,n,seed=2026,details=details)
    print(f'Floyd: {rounds} rondas, {attempts} intento(s), {degenerate} colisiones no utiles')
    for row in details.get('rondas_iniciales', []):
        print(f"ronda {row['ronda']}: tortuga={row['tortuga']}, liebre={row['liebre']}")
    collision = details['colision']
    print(f"Colision R={collision['R']}")
    print(f"({collision['denominador']}) * k = {collision['numerador']} (mod {n})")
    print(f'k recuperado={found}; k de control={k_control}; correcto={found==k_control}')
    assert found==k_control and C.mul(P,found)==Q


def summarize(rows: list[dict]):
    import pandas as pd
    df = pd.DataFrame(rows)
    summary = df.groupby('bits', as_index=False).agg(
        n=('n','first'), ensayos=('segundos','count'),
        tiempo_mediano_s=('segundos','median'), pasos_medianos=('pasos','median'),
        correctos=('verificado_pari','sum'))
    return df, summary


def plot_summary(df, summary, output: Path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8.6,4.7))
    for bits in sorted(df['bits'].unique()):
        times = df.loc[df.bits==bits,'segundos'].to_numpy()
        offsets = [-.62,-.31,0,.31,.62]
        ax.scatter([bits+offsets[i % len(offsets)] for i in range(len(times))], times,
            color='#7CA6C1', s=38, alpha=.8,
            label='Cada ensayo' if bits==min(df.bits) else None)
    ax.plot(summary.bits, summary.tiempo_mediano_s, marker='o', markersize=8,
            linewidth=2.2, color='#24557C', label='Mediana de ensayos')
    ax.set(title='Tiempo de recuperacion con Pollard rho',
        xlabel='Tamano de p (bits)', ylabel='Tiempo (s; escala logaritmica)')
    ax.set_xticks(sorted(df.bits.unique()))
    ax.set_yscale('log')
    ax.grid(axis='y', alpha=.22)
    ax.spines[['top','right']].set_visible(False)
    ax.legend(frameon=False)
    fig.tight_layout()
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=170, bbox_inches='tight')
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description='ECC Variante B: generar curvas y atacar ECDLP.')
    parser.add_argument('--bits', nargs='+', type=int, choices=BITS, default=BITS,
                        help='Tamanos que se ejecutaran (por defecto: 24 32 40).')
    parser.add_argument('--repeticiones', type=int, default=5,
                        help='Cantidad de ataques por tamano (por defecto: 5).')
    parser.add_argument('--salida', type=Path, default=Path('resultados'),
                        help='Directorio donde guardar CSV y grafica.')
    parser.add_argument('--sin-demo', action='store_true', help='Omitir demostracion de k=1337.')
    args = parser.parse_args()
    if args.repeticiones <= 0:
        parser.error('--repeticiones debe ser mayor que cero')

    instances = {bits: generate_curve(bits) for bits in args.bits}
    curves = [dict(bits=b,p=ins.curve.p,a=ins.curve.a,b=ins.curve.b,N=ins.N,
                   n=ins.n,h=ins.h,Px=ins.P[0],Py=ins.P[1]) for b,ins in instances.items()]
    write_csv(args.salida/'curvas.csv',curves)
    print('Curvas generadas:')
    for c in curves:
        print(f"  {c['bits']} bits: p={c['p']}; N={c['N']}; n={c['n']}; h={c['h']}; "
              f"a={c['a']}; b={c['b']}; P=({c['Px']},{c['Py']})")
    if not args.sin_demo and 24 in instances:
        display_demo(instances[24])
    results = run_experiments(instances, args.repeticiones)
    df, summary = summarize(results)
    write_csv(args.salida/'ensayos.csv',results)
    summary.to_csv(args.salida/'resumen.csv',index=False)
    plot_summary(df, summary, args.salida/'grafica_tiempos.png')
    print('\nResumen (tiempos medidos en este equipo):')
    print(summary.to_string(index=False))
    print(f'\nArchivos creados en: {args.salida.resolve()}')

if __name__ == '__main__':
    main()
