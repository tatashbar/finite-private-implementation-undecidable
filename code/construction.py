#!/usr/bin/env python3
"""Exact, factored compiler for the counter-program reduction.

Coordinates of x and y are (program, counter1, counter2, clock, marker).
A program is a list with instruction rows:
  ["inc", k, next]             k in {1,2}
  ["dec", k, zero, nonzero]
  ["halt"]
Targets are specified by initial counters, not by the simulation result.
No universal program or halting oracle is implemented here. The compiler
is valid for any input table, including a fixed universal program.

What this module computes: guards and branch maps, the coefficients of h,
the moments M_alpha, the constants C, A_0 and rho, target cells, orbit
prefixes and weights, single correction cells and single adjacent-gain cells.
It does not enumerate actions or chain orders, does not evaluate payoffs of
action profiles and does not compute rationalizable sets. Coefficient queries
(Game.test_payoffs) are practical only for low exponents: for the fixture a
cell with exponent 1 in nine coordinates takes a fraction of a second, while
exponent 2 in nine coordinates did not finish within 300 seconds.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod

NVAR = 10
ZERO = (0,) * NVAR
DIM = 5
B = (F(1, 4), F(1), F(1), F(1), F(1, 4))
POLY0 = (0,) * DIM

def require(cond, msg):
    if not cond:
        raise ValueError(msg)

def monomial(x, exponents):
    return prod(v ** e for v, e in zip(x, exponents))

def exp_unit(i, n=DIM):
    return tuple(int(k == i) for k in range(n))

def add_exp(a, b):
    return tuple(x + y for x, y in zip(a, b))

def univariate_product(p, q):
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return tuple(out)

def poly_value(coeffs, x):
    value = F(0)
    for c in reversed(coeffs):
        value = value*x + c
    return value

def lagrange_coeffs(nodes, j):
    z = nodes[j]
    p = (F(1),)
    for k, v in enumerate(nodes):
        if k != j:
            p = univariate_product(p, (-v/(z-v), 1/(z-v)))
    return p

class Branch:
    """Each output is (scale, input coordinate, shift)."""
    def __init__(self, outputs, guards=()):
        self.outputs = tuple(outputs)
        self.guards = tuple(guards)

    def permitted_input(self, x):
        return all(x[k] == v for k,v in self.guards)

    def image(self, x):
        return tuple(scale*x[k]+shift for scale,k,shift in self.outputs)

    def square(self, x, y):
        return sum((x[k]-v)**2 for k,v in self.guards) + sum(
            (a-b)**2 for a,b in zip(y, self.image(x)))

    def coefficients(self):
        forms = [{exp_unit(k,NVAR):F(1), ZERO:-v} for k,v in self.guards]
        for j,(scale,k,shift) in enumerate(self.outputs):
            forms.append({exp_unit(DIM+j,NVAR):F(1),
                          exp_unit(k,NVAR):-scale, ZERO:-shift})
        out = defaultdict(F)
        for form in forms:
            for e, a in form.items():
                for f,b in form.items():
                    out[add_exp(e,f)] += a*b
        return tuple((e,c) for e,c in out.items() if c)

class Program:
    def __init__(self, instructions, initial=0):
        self.instructions = tuple(tuple(x) for x in instructions)
        self.initial = initial
        n = len(instructions)
        require(isinstance(initial,int) and 0<=initial<n, "bad initial instruction")
        require(sum(inst == ("halt",) for inst in self.instructions)==1,
                "program must have one halt instruction")
        self.codes = tuple(F(3,4)+F(j,4*max(1,n-1)) for j in range(n))
        self.branch = []
        for j,inst in enumerate(self.instructions):
            op = inst[0]
            if op == "halt":
                self.branch.append(self.build(j,j,0,1,0))
            elif op == "inc":
                _,k,dest = inst
                require(k in (1,2) and 0<=dest<n, "bad increment")
                self.branch.append(self.build(j,dest,k,F(1,2),F(1,2)))
            elif op == "dec":
                _,k,zero,positive = inst
                require(k in (1,2) and 0<=zero<n and 0<=positive<n, "bad test")
                self.branch.append(self.build(j,zero,k,1,F(1,2),((k,F(1)),)))
                self.branch.append(self.build(j,positive,k,2,F(1,2)))
            else:
                raise ValueError("unknown instruction")
        for offsets in product((0,1), repeat=4):
            out = tuple((2,k,-B[k]*offsets[k]) for k in range(4))+((0,4,0),)
            self.branch.append(Branch(out))

    def build(self, source, target, changed, multiplier, clock, more=()):
        pairs = [(0,0,self.codes[target]),(1,1,0),(1,2,0),(clock,3,0),(0,4,0)]
        if changed in (1,2):
            pairs[changed] = (multiplier,changed,0)
        return Branch(pairs,((0,self.codes[source]),)+more)

    def anchor(self, n1, n2):
        require(isinstance(n1,int) and isinstance(n2,int) and min(n1,n2)>=0,
                "initial counters must be nonnegative integers")
        return (self.codes[self.initial], F(1,2**n1), F(1,2**n2), F(1), F(1))

    def successors(self, x):
        return tuple(sorted(set(
            y for branch in self.branch
            if branch.permitted_input(x)
            for y in (branch.image(x),)
            if all(0<=v<=1 for v in y))))

    def square_product(self, x, y):
        return prod(branch.square(x,y) for branch in self.branch)

    def orbit_prefix(self, anchor, steps):
        result = [anchor]
        for _ in range(steps):
            x = result[-1]
            if x[3] == 0:
                break
            options = self.successors(x)
            require(len(options)==1, "expected a unique encoded machine successor")
            result.append(options[0])
        return tuple(result)

class Game:
    def __init__(self, program):
        self.program = program
        self.factors = tuple(g.coefficients() for g in program.branch)
        # Safe degree bound in EACH variable; need not be the minimum bound.
        self.R = max(2,2*len(self.factors))
        self.S = 1 << (self.R-1).bit_length()
        self.nodes = tuple(tuple(a*F(j,self.S) for j in range(self.S+1)) for a in B)
        self.basis = tuple(tuple(lagrange_coeffs(p[:self.R+1],j)
                                 for j in range(self.R+1)) for p in self.nodes)
        self.point_weight = F(1,(self.S+1)**DIM)
        self.C = max(F(1),prod(max(sum(abs(c) for c in row) for row in axis)
                               for axis in self.basis))
        self.anchor_mass = min(F(1,8),self.point_weight/(16*self.C))
        self.rho = min(self.point_weight/8,self.point_weight/(32*self.C))

    @lru_cache(None)
    def moment(self, alpha):
        require(len(alpha)==DIM and all(0<=a<=self.R for a in alpha), "bad exponent")
        return prod(sum(v**a for v in ns)/len(ns) for a,ns in zip(alpha,self.nodes))

    def target(self, anchor, alpha, beta):
        p = self.anchor_mass*monomial(anchor,alpha)/self.moment(alpha)
        q = self.anchor_mass*monomial(anchor,beta)/self.moment(beta)
        return tuple((p if i else 1-p)*(q if j else 1-q)
                     for i,j in product((0,1),repeat=2))

    def orbit_weights(self, prefix):
        return (self.anchor_mass,)+tuple(self.rho/F(2)**(i-1)
                 for i in range(1,len(prefix)))

    def correction(self, indices, prefix, weights):
        """One correction cell in D*, without materializing the tensor."""
        return -sum(m*prod(poly_value(axis[j],x[k])
                           for k,(axis,j) in enumerate(zip(self.basis,indices)))
                    for x,m in zip(prefix,weights))

    def reserve_successor(self, x):
        return tuple(2*x[k] if 2*x[k]<=B[k] else 2*x[k]-B[k]
                     for k in range(4))+(F(0),)

    @lru_cache(None)
    def _coefficient(self, first_factor, power):
        if first_factor==len(self.factors):
            return F(not any(power))
        return sum(c*self._coefficient(first_factor+1,
                   tuple(a-b for a,b in zip(power,v)))
                   for v,c in self.factors[first_factor]
                   if all(a>=b for a,b in zip(power,v)))

    def test_payoffs(self, alpha, beta, rival_b):
        coeff = self._coefficient(0, alpha+beta)
        w = F(not any(alpha+beta))+max(F(0),-coeff)
        m = self.moment(alpha)*self.moment(beta)
        cost = self.rho*self.moment(exp_unit(3)) if (
                    alpha==exp_unit(3) and beta==POLY0) else F(0)
        return (m*w*rival_b-cost, m*(w+coeff)*rival_b-cost)

    @staticmethod
    def tie_payoff(alpha,beta,step_alpha,step_beta):
        return int((alpha,beta)==(step_alpha,step_beta))-int((alpha,beta)==(step_alpha,POLY0))

    def calibration_payoff(self,alpha,beta,exponent,coordinate,rival_bit):
        succ=add_exp(exponent,exp_unit(coordinate))
        return (self.moment(exponent)*rival_bit*int((alpha,beta)==(exponent,POLY0))
                -self.moment(succ)*int((alpha,beta)==(succ,POLY0)))

    def marker_payoff(self,alpha,beta):
        return (self.moment(exp_unit(4))*int((alpha,beta)==(exp_unit(4),POLY0))
                -F(1,2)*int((alpha,beta)==(POLY0,POLY0)))
