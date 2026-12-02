/*
This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/
#include <nanobind/nanobind.h>
#include "pykdtree.h"

using namespace nb::literals;

/**
 * \brief Throws if queries can not be performed from the host
 */
template <typename KdTree>
void CheckHostQuery(const KdTree& pytree, int queryDevice)
{
    RequireHost(pytree.device_type(), "rangeNeighbors is only supported for KdTree stored on the CPU");
    RequireHost(queryDevice, "rangeNeighbors only supports CPU arrays");
}

template <typename Scalar, unsigned int Dim>
void RegisterKDTree(nb::module_& m)
{
    using IndexType  = long long int;
    using PointCloud = PyPointCloud<Scalar, Dim>;
    using Point      = typename PointCloud::Point;

    using KdTree = PyKDTree<PointCloud>;

    // Range queries for multiple positions, each with its own radius (or a single broadcast one)
    auto rangeNeighborsMulti = [](const KdTree& pytree, const PyVectorArray<Point>& v, const PyScalarArray<Point>& _t) {
        CheckHostQuery(pytree, v.device_type());
        CheckHostQuery(pytree, _t.device_type());

        // Overload for multiple positions
        // Unfortunately we do not have access to the number of indices that will be returned.
        // We use a vector for insertion. But we have to copy the data to obtain a dlpack array.
        std::vector<std::vector<IndexType>> results(v.shape(0));
        PyScalarArray<Point> rs = PyScalarArray<Point>(broadcastArrayTo<Scalar, 1>(_t, {v.shape(0)}));

        const auto tree   = pytree.view(); // Queries reference the tree
        IndexType maxSize = 0;
        for (size_t i = 0; i < v.shape(0); ++i)
        {
            const auto pos    = PyVectorArrayIndex<Point>(v, i);
            const auto radius = PyScalarArrayIndex<Point>(rs, i);

            for (const auto& j : tree.rangeNeighbors(pos, radius))
                results[i].push_back(j);

            maxSize = std::max(maxSize, (IndexType)results[i].size());
        }

        IndexType* newData = new IndexType[maxSize * v.shape(0)];
        for (size_t i = 0; i < v.shape(0); ++i)
        {
            std::memcpy(newData + i * maxSize, results[i].data(), results[i].size() * sizeof(IndexType));
            // We set a negative index when this is not covered.
            for (size_t j = results[i].size(); j < maxSize; ++j)
                *(newData + j + i * maxSize) = -1;
        }
        return nb::ndarray<nb::array_api>(newData, {v.shape(0), (size_t)maxSize}, PyArrayDeleter(newData),
                                          {maxSize, 1}, nb::dtype<IndexType>(), nb::device::cpu::value);
    };

    const std::string treeName = "KdTree" + PointCloud::PointName;
    nb::class_<KdTree>(m, treeName.c_str())
        .def(nb::init<const PointCloud&, bool>(), "pc"_a, "dense"_a = true)
        .def(nb::init<const PyVectorArray<Point>&, bool>(), "pos"_a, "dense"_a = true)
        .def("toDevice", &KdTree::toDevice, "device"_a, "device_id"_a = 0)
        .def_prop_ro("device_type", [](const KdTree& pytree) { return int(pytree.device_type()); })
        .def_prop_ro("device_id", [](const KdTree& pytree) { return int(pytree.device_id()); })
        .def("rangeNeighbors",
             [](const KdTree& pytree, const PyVector<Point>& pos, Scalar radius) {
                 CheckHostQuery(pytree, pos.device_type());

                 // Overload for a single position
                 // Unfortunately we do not have access to the number of indices that will be returned.
                 // We use a vector for insertion. But we have to copy the data to obtain a dlpack array.
                 std::vector<IndexType> result;
                 const auto tree = pytree.view(); // Queries reference the tree
                 for (const auto& i : tree.rangeNeighbors(PyVectorToVector<Point>(pos), radius))
                     result.push_back(i);

                 IndexType* newData = new IndexType[result.size()];
                 std::memcpy(newData, result.data(), result.size() * sizeof(IndexType));

                 return nb::ndarray<nb::array_api>(newData, {result.size()}, PyArrayDeleter(newData), {1},
                                                   nb::dtype<IndexType>(), nb::device::cpu::value);
             })
        .def("rangeNeighbors", rangeNeighborsMulti, "pos"_a, "radius"_a)
        .def(
            "rangeNeighbors",
            [&](const KdTree& pytree, const PyVectorArray<Point>& v, Scalar radius) { // B
                auto radii = CreateDeviceArray<Scalar>({1}, nb::device::cpu::value);
                *static_cast<Scalar*>(radii.data()) = radius;
                
                return rangeNeighborsMulti(pytree, v, PyScalarArray<Point>(radii));
            }, "pos"_a, "radius"_a);
}

void RegisterSpatialPartitioning(nb::module_& m, nb::module_& internal)
{
    RegisterKDTree<double, 2>(m);
    RegisterKDTree<double, 3>(m);
    RegisterKDTree<float, 2>(m);
    RegisterKDTree<float, 3>(m);
}
