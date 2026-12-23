// Copyright (C) 2024 FEniCS Project
//
// SPDX-License-Identifier: LGPL-3.0-or-later
//
// MSVC complex number compatibility header.
//
// Provides a C99-compatible complex number interface on Windows/MSVC
// by wrapping std::complex<double> and std::complex<float>. The
// generated kernel code must be compiled as C++ (/TP flag) when this
// header is included.
//
// Type names emitted by FFCx on win32:
//   double_Complex  (replaces  double _Complex)
//   float_Complex   (replaces  float _Complex)
//
// The imaginary unit I and all C99 math function names (csqrt, cabs,
// creal, cimag, ...) are defined as inline wrappers so that the
// generated kernel code requires no other changes.

#pragma once
#ifdef _MSC_VER
#ifdef __cplusplus

#include <complex>
#include <cmath>

using double_Complex = std::complex<double>;
using float_Complex  = std::complex<float>;

// Imaginary unit — matches the literal format  (re + I*im)
constexpr double_Complex I(0.0, 1.0);

// --- double complex math functions ---
inline double_Complex csqrt (double_Complex z) { return std::sqrt(z); }
inline double_Complex cexp  (double_Complex z) { return std::exp(z); }
inline double_Complex clog  (double_Complex z) { return std::log(z); }
inline double_Complex cpow  (double_Complex z, double_Complex w) { return std::pow(z, w); }
inline double_Complex ccos  (double_Complex z) { return std::cos(z); }
inline double_Complex csin  (double_Complex z) { return std::sin(z); }
inline double_Complex ctan  (double_Complex z) { return std::tan(z); }
inline double_Complex ccosh (double_Complex z) { return std::cosh(z); }
inline double_Complex csinh (double_Complex z) { return std::sinh(z); }
inline double_Complex ctanh (double_Complex z) { return std::tanh(z); }
inline double_Complex cacos (double_Complex z) { return std::acos(z); }
inline double_Complex casin (double_Complex z) { return std::asin(z); }
inline double_Complex catan (double_Complex z) { return std::atan(z); }
inline double_Complex cacosh(double_Complex z) { return std::acosh(z); }
inline double_Complex casinh(double_Complex z) { return std::asinh(z); }
inline double_Complex catanh(double_Complex z) { return std::atanh(z); }
inline double          cabs (double_Complex z) { return std::abs(z); }
inline double          creal(double_Complex z) { return z.real(); }
inline double          cimag(double_Complex z) { return z.imag(); }
inline double_Complex  conj (double_Complex z) { return std::conj(z); }

// --- float complex math functions ---
inline float_Complex  csqrtf (float_Complex z) { return std::sqrt(z); }
inline float_Complex  cexpf  (float_Complex z) { return std::exp(z); }
inline float_Complex  clogf  (float_Complex z) { return std::log(z); }
inline float_Complex  cpowf  (float_Complex z, float_Complex w) { return std::pow(z, w); }
inline float_Complex  ccosf  (float_Complex z) { return std::cos(z); }
inline float_Complex  csinf  (float_Complex z) { return std::sin(z); }
inline float_Complex  ctanf  (float_Complex z) { return std::tan(z); }
inline float_Complex  ccoshf (float_Complex z) { return std::cosh(z); }
inline float_Complex  csinhf (float_Complex z) { return std::sinh(z); }
inline float_Complex  ctanhf (float_Complex z) { return std::tanh(z); }
inline float_Complex  cacosf (float_Complex z) { return std::acos(z); }
inline float_Complex  casinf (float_Complex z) { return std::asin(z); }
inline float_Complex  catanf (float_Complex z) { return std::atan(z); }
inline float_Complex  cacoshf(float_Complex z) { return std::acosh(z); }
inline float_Complex  casinhf(float_Complex z) { return std::asinh(z); }
inline float_Complex  catanhf(float_Complex z) { return std::atanh(z); }
inline float           cabsf (float_Complex z) { return std::abs(z); }
inline float           crealf(float_Complex z) { return z.real(); }
inline float           cimagf(float_Complex z) { return z.imag(); }
inline float_Complex   conjf (float_Complex z) { return std::conj(z); }

#endif // __cplusplus
#endif // _MSC_VER
