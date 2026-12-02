# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at http://mozilla.org/MPL/2.0/.

# Code fragments of the PyPonca user manual (doc/src/ponca_pyponca.mdoc), runnable as a whole.
# The code between each pair of snippet markers is shown in the documentation.

import numpy as np
import pyponca

pos     = np.random.uniform(-1, 1, (1000, 3))
normals = pos / np.linalg.norm(pos, axis=1, keepdims=True)

# [pointcloud]
cloud = pyponca.PointCloud(pos)           # Positions only
cloud = pyponca.PointCloud(pos, normals)  # Positions and normals
devicecloud = cloud.toDevice(pos)         # Copy of the point cloud on the device of pos, see below
# [pointcloud]

# [kdtree]
tree = pyponca.KDTree(cloud)         # From a PointCloud (or a raw (N, D) array)
tree = pyponca.KDTree(cloud, False)  # Second argument selects the storage, see below
tree = tree.toDevice(pos)            # Copy of the tree and of its points on the device of pos, see below
# [kdtree]

fit = pyponca.APSS()
fit.setNeighborFilter(pos, 0.2)

# [results]
fit.addComputation(pyponca.Computation.POTENTIAL)
fit.addComputation(pyponca.Computation.PRIMITIVE_GRADIENT)
output = fit.compute(tree)

potential, gradient = output.results  # np arrays, as pos is a np array
status = output.fitStatus
# [results]

# [fit_status]
stable   = status == pyponca.FitResult.STABLE  # Boolean mask of shape (M,)
gradient = gradient[stable]
# [fit_status]

# [backends]
pyponca.set_backend("torch")                  # Every result is now a torch.Tensor
pyponca.get_backend()                         # "torch"
potential, gradient = fit.compute(tree).results

pyponca.set_backend("auto")                   # Default: same library as the inputs
raw = fit.compute(tree, backend=None)         # This call only: raw DLPack arrays (or backend="dlpack")
potential = np.from_dlpack(raw.results[0])

ids = tree.rangeNeighbors(pos[0], 0.1, backend="torch")  # Also for KDTree queries
# [backends]
