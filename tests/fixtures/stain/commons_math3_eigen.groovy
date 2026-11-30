// Dump Apache commons-math3 EigenDecomposition (the solver QuPath 0.7.0's
// EstimateStainVectors uses) for a list of symmetric 3x3 matrices, so a port
// can reproduce its eigenvalue ORDER and eigenvector SIGN convention exactly.
// Usage: QuPath script -a matrices.json -a out.json commons_math3_eigen.groovy
import org.apache.commons.math3.linear.*
import qupath.lib.io.GsonTools
def gson = GsonTools.getInstance(false)
double[][][] mats = gson.fromJson(new File(args[0]).text, double[][][].class)
def out = []
for (a in mats) {
  def ed = new EigenDecomposition(MatrixUtils.createRealMatrix(a))
  out << [matrix: a, eigenvalues: ed.getRealEigenvalues(), eigenvectors: (0..2).collect { ed.getEigenvector(it).toArray() }]
}
new File(args[1]).text = gson.toJson(out)
