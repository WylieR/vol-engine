#include "vol_engine/black_scholes.hpp"

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;

// Private compiled extension installed as vol_engine._core
PYBIND11_MODULE(_core, m) {
  m.doc() = "Compiled C++20 core bindings for vol-engine";

  py::class_<vol_engine::SummaryStats>(m, "SummaryStats")
      .def_readonly("mean", &vol_engine::SummaryStats::mean)
      .def_readonly("variance", &vol_engine::SummaryStats::variance);

  m.def("compute_summary", &vol_engine::compute_summary, py::arg("values"),
        "Compute sample mean and unbiased variance in C++20");
}