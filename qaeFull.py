import numpy as np
from matplotlib import pyplot as plt

from qiskit import QuantumCircuit
from qiskit_aer import Aer 
from qiskit import *
from qiskit.compiler import transpile
from qiskit.quantum_info.operators import Operator

from qiskit.visualization import plot_histogram
import numpy as np
import math
from poissonQAEFull import *

simulator = Aer.get_backend('aer_simulator')
kappa = 4


def s0operator(n_qubits):
    qc = QuantumCircuit(n_qubits, name="S_0")
    qc.x(range(n_qubits))
    # multi controlled Z via multi controlled X function
    qc.h(n_qubits - 1)
    qc.mcx(list(range(n_qubits - 1)), n_qubits - 1)
    qc.h(n_qubits - 1)
    qc.x(range(n_qubits))
    qc.global_phase = np.pi
    return qc

def sChiOperator(n_qubits, n_ancilla):
    qc = QuantumCircuit(n_qubits, name="S_chi")
    qc.z(n_qubits - 1 - n_ancilla)
    return qc

def iqft():
    base = QuantumRegister(0, 'base')
    ancilla = QuantumRegister(5, 'ancilla')
    circ = QuantumCircuit(base, ancilla)
    qc = qft_inverse5(circ,ancilla)
    return qc


imax = 15
# f(i) = i / imax

# c = 1/2
c = 1/4
def operatorF():
    base = QuantumRegister(4, 'base')
    rotation = QuantumRegister(1, 'rotation')
    circ = QuantumCircuit(base, rotation)
    circ.ry(np.pi/2 - 2*c,4)
    for i in range(4):
        circ.cry(2**(i+2)/imax*c,i,4)
    return circ

def operatorFInv():
    base = QuantumRegister(4, 'base')
    rotation = QuantumRegister(1, 'rotation')
    circ = QuantumCircuit(base, rotation)
    for i in range(3,-1,-1):
        circ.cry(-2**(i+2)/imax*c,i,4)
    circ.ry(-np.pi/2 + 2*c,4)
    return circ

def operatorA():
    base = QuantumRegister(6, 'base')
    ancilla = QuantumRegister(6, 'ancilla')
    circ = QuantumCircuit(base, ancilla)
    qc = poissonCircuit()  # 5 base, 6 ancilla, 4 measurement # one additional base reserved for rotation of F
    f = operatorF()        # 4 base, 1 rotation
    circuit = circ.compose(qc, qubits=[0,1,2,3,4,5,6,7,8,9,10,11])
    circuit = qc.compose(f, qubits=[1,2,3,4,5])
    return circuit

def operatorAInv():
    base = QuantumRegister(6, 'base')
    ancilla = QuantumRegister(6, 'ancilla')
    circ = QuantumCircuit(base, ancilla)
    finv = operatorFInv()
    qc = poissonCircuitInv()
    circ = circ.compose(finv, qubits=[1,2,3,4,5])
    circuit = circ.compose(qc,qubits=[0,1,2,3,4,5,6,7,8,9,10,11])
    return circuit


def testF():
    base = QuantumRegister(4, 'base')
    rotation = QuantumRegister(1, 'rotation')
    measurement = ClassicalRegister(4, 'measurement')
    circ = QuantumCircuit(base, rotation, measurement)
    f = operatorF()
    g = operatorFInv()
    circ = circ.compose(f, qubits=[0,1,2,3,4] )
    circuit = circ.compose(g, qubits=[0,1,2,3,4])
    circuit.draw('mpl',fold=30, filename="FFinv.png")
    circuit.measure([0,1,2,3], measurement)
    return circuit




def groverOperator():
    base = QuantumRegister(6, 'base')
    ancilla = QuantumRegister(6, 'ancilla')
    circ = QuantumCircuit(base, ancilla)
    sx = sChiOperator(6,0)
    aInv = operatorAInv()
    s0 = s0operator(6)
    a = operatorA()
    circ = circ.compose(sx, qubits=[0,1,2,3,4,5])
    circ = circ.compose(aInv, qubits=[0,1,2,3,4,5,6,7,8,9,10,11])
    circ = circ.compose(s0, qubits=[0,1,2,3,4,5])
    circ = circ.compose(a, qubits=[0,1,2,3,4,5,6,7,8,9,10,11])
    return circ

def groverOperatorPower(n):
    base = QuantumRegister(6, 'base')
    ancilla = QuantumRegister(6, 'ancilla')
    circ = QuantumCircuit(base, ancilla)
    for i in range(2**n):
        circ = circ.compose(groverOperator(), qubits=[0,1,2,3,4,5,6,7,8,9,10,11])
    return circ

def qae():
    base = QuantumRegister(6, 'base')
    ancilla = QuantumRegister(6+5, 'ancilla')
    measurement = ClassicalRegister(5, 'measurement')
    circ = QuantumCircuit(base, ancilla, measurement)
    circ = circ.compose(operatorA(), qubits=[0,1,2,3,4,5,6,7,8,9,10,11])
    circ.h(12)
    circ.h(13)
    circ.h(14)
    circ.h(15)
    circ.h(16)

    Q = groverOperatorPower(0)
    cQ = Q.control(1)
    circ.append(cQ,[12,0,1,2,3,4,5,6,7,8,9,10,11])

    Q2 = groverOperatorPower(1)
    cQ2 = Q2.control(1)
    circ.append(cQ2,[13,0,1,2,3,4,5,6,7,8,9,10,11])

    Q4 = groverOperatorPower(2)
    cQ4 = Q4.control(1)
    circ.append(cQ4,[14,0,1,2,3,4,5,6,7,8,9,10,11])

    Q8 = groverOperatorPower(3)
    cQ8 = Q8.control(1)
    circ.append(cQ8,[15,0,1,2,3,4,5,6,7,8,9,10,11])

    Q16 = groverOperatorPower(4)
    cQ16 = Q16.control(1)
    circ.append(cQ16,[16,0,1,2,3,4,5,6,7,8,9,10,11])

    circ = circ.compose(iqft(),qubits=[12,13,14,15,16])
    circ.measure([12,13,14,15,16],measurement)
    return circ
 

circ = qae()
qc_compiled = transpile(circ, simulator)
result = simulator.run(qc_compiled, shots=100).result()
counts = result.get_counts(qc_compiled)
plot_histogram(counts, title='Quantum Amplitude Estimation')
plt.show()
print(counts)