#pragma once
// MSVC complex number support for FFCx generated kernels.
//
// MSVC does not support C99 _Complex in C mode.  When FFCx compiles kernels
// that use complex scalar types on Windows, the kernel is compiled as C++
// (the .c file is renamed .cpp so MSVC uses /Tp).
//
// CFFI declares float_Complex and double_Complex as plain C structs:
//
//   typedef struct { float  real, imag; } float_Complex;
//   typedef struct { double real, imag; } double_Complex;
//
// so we must match that layout exactly (CFFI's generated C++ code accesses
// s->real and s->imag as struct fields, not as std::complex<> methods).
//
// We therefore define the two types as C++ structs with the same fields and
// add operator overloads so that the generated kernels can use the usual
// arithmetic operators.
#ifdef _MSC_VER
#ifdef __cplusplus

#include <cmath>

// Signal to ufcx.h that we provide float_Complex/double_Complex replacements
// for C99 _Complex, so it should NOT define UFCX_NO_COMPLEX.
#define UFCX_MSVC_COMPLEX_SUPPORT

struct float_Complex
{
  float real, imag;

  constexpr float_Complex() noexcept : real(0), imag(0) {}
  constexpr float_Complex(float r, float i = 0) noexcept : real(r), imag(i) {}

  float_Complex& operator+=(float_Complex o) noexcept
  {
    real += o.real;
    imag += o.imag;
    return *this;
  }
  float_Complex& operator-=(float_Complex o) noexcept
  {
    real -= o.real;
    imag -= o.imag;
    return *this;
  }
  float_Complex& operator*=(float_Complex o) noexcept
  {
    float r = real * o.real - imag * o.imag;
    imag = real * o.imag + imag * o.real;
    real = r;
    return *this;
  }
  float_Complex& operator/=(float_Complex o) noexcept
  {
    float d = o.real * o.real + o.imag * o.imag;
    float r = (real * o.real + imag * o.imag) / d;
    imag = (imag * o.real - real * o.imag) / d;
    real = r;
    return *this;
  }
};

inline float_Complex operator+(float_Complex a, float_Complex b) noexcept
{
  return {a.real + b.real, a.imag + b.imag};
}
inline float_Complex operator-(float_Complex a, float_Complex b) noexcept
{
  return {a.real - b.real, a.imag - b.imag};
}
inline float_Complex operator*(float_Complex a, float_Complex b) noexcept
{
  return {a.real * b.real - a.imag * b.imag, a.real * b.imag + a.imag * b.real};
}
inline float_Complex operator/(float_Complex a, float_Complex b) noexcept
{
  float d = b.real * b.real + b.imag * b.imag;
  return {(a.real * b.real + a.imag * b.imag) / d,
          (a.imag * b.real - a.real * b.imag) / d};
}
inline float_Complex operator+(float_Complex a, float b) noexcept
{
  return {a.real + b, a.imag};
}
inline float_Complex operator+(float a, float_Complex b) noexcept { return b + a; }
inline float_Complex operator-(float_Complex a, float b) noexcept
{
  return {a.real - b, a.imag};
}
inline float_Complex operator-(float a, float_Complex b) noexcept
{
  return {a - b.real, -b.imag};
}
inline float_Complex operator*(float_Complex a, float b) noexcept
{
  return {a.real * b, a.imag * b};
}
inline float_Complex operator*(float a, float_Complex b) noexcept { return b * a; }
inline float_Complex operator/(float_Complex a, float b) noexcept
{
  return {a.real / b, a.imag / b};
}
inline float_Complex operator/(float a, float_Complex b) noexcept
{
  float d = b.real * b.real + b.imag * b.imag;
  return {a * b.real / d, -a * b.imag / d};
}
inline float_Complex operator-(float_Complex a) noexcept { return {-a.real, -a.imag}; }

struct double_Complex
{
  double real, imag;

  constexpr double_Complex() noexcept : real(0), imag(0) {}
  constexpr double_Complex(double r, double i = 0) noexcept : real(r), imag(i) {}
  // Allow implicit promotion from float_Complex
  constexpr double_Complex(float_Complex fc) noexcept
      : real(fc.real), imag(fc.imag)
  {
  }

  double_Complex& operator+=(double_Complex o) noexcept
  {
    real += o.real;
    imag += o.imag;
    return *this;
  }
  double_Complex& operator-=(double_Complex o) noexcept
  {
    real -= o.real;
    imag -= o.imag;
    return *this;
  }
  double_Complex& operator*=(double_Complex o) noexcept
  {
    double r = real * o.real - imag * o.imag;
    imag = real * o.imag + imag * o.real;
    real = r;
    return *this;
  }
  double_Complex& operator/=(double_Complex o) noexcept
  {
    double d = o.real * o.real + o.imag * o.imag;
    double r = (real * o.real + imag * o.imag) / d;
    imag = (imag * o.real - real * o.imag) / d;
    real = r;
    return *this;
  }
};

inline double_Complex operator+(double_Complex a, double_Complex b) noexcept
{
  return {a.real + b.real, a.imag + b.imag};
}
inline double_Complex operator-(double_Complex a, double_Complex b) noexcept
{
  return {a.real - b.real, a.imag - b.imag};
}
inline double_Complex operator*(double_Complex a, double_Complex b) noexcept
{
  return {a.real * b.real - a.imag * b.imag, a.real * b.imag + a.imag * b.real};
}
inline double_Complex operator/(double_Complex a, double_Complex b) noexcept
{
  double d = b.real * b.real + b.imag * b.imag;
  return {(a.real * b.real + a.imag * b.imag) / d,
          (a.imag * b.real - a.real * b.imag) / d};
}
inline double_Complex operator+(double_Complex a, double b) noexcept
{
  return {a.real + b, a.imag};
}
inline double_Complex operator+(double a, double_Complex b) noexcept { return b + a; }
inline double_Complex operator-(double_Complex a, double b) noexcept
{
  return {a.real - b, a.imag};
}
inline double_Complex operator-(double a, double_Complex b) noexcept
{
  return {a - b.real, -b.imag};
}
inline double_Complex operator*(double_Complex a, double b) noexcept
{
  return {a.real * b, a.imag * b};
}
inline double_Complex operator*(double a, double_Complex b) noexcept { return b * a; }
inline double_Complex operator/(double_Complex a, double b) noexcept
{
  return {a.real / b, a.imag / b};
}
inline double_Complex operator/(double a, double_Complex b) noexcept
{
  double d = b.real * b.real + b.imag * b.imag;
  return {a * b.real / d, -a * b.imag / d};
}
inline double_Complex operator-(double_Complex a) noexcept { return {-a.real, -a.imag}; }

// Imaginary unit (matches the C99 _Complex_I macro).
static constexpr double_Complex I{0.0, 1.0};

// --- C99 complex math wrappers (double) ---
inline double_Complex csqrt(double_Complex z)
{
  double r = std::sqrt(z.real * z.real + z.imag * z.imag);
  double re = std::sqrt((r + z.real) / 2.0);
  double im = (z.imag >= 0 ? 1.0 : -1.0) * std::sqrt((r - z.real) / 2.0);
  return {re, im};
}
inline double_Complex cexp(double_Complex z)
{
  double er = std::exp(z.real);
  return {er * std::cos(z.imag), er * std::sin(z.imag)};
}
inline double_Complex clog(double_Complex z)
{
  return {std::log(std::sqrt(z.real * z.real + z.imag * z.imag)),
          std::atan2(z.imag, z.real)};
}
inline double_Complex cpow(double_Complex base, double_Complex exp)
{
  return cexp(exp * clog(base));
}
inline double_Complex ccos(double_Complex z)
{
  return {std::cos(z.real) * std::cosh(z.imag), -std::sin(z.real) * std::sinh(z.imag)};
}
inline double_Complex csin(double_Complex z)
{
  return {std::sin(z.real) * std::cosh(z.imag), std::cos(z.real) * std::sinh(z.imag)};
}
inline double_Complex ctan(double_Complex z) { return csin(z) / ccos(z); }
inline double_Complex cacos(double_Complex z)
{
  double_Complex i{0, 1}, ni{0, -1};
  return ni * clog(z + i * csqrt({1.0 - z.real * z.real + z.imag * z.imag,
                                   -2.0 * z.real * z.imag}));
}
inline double_Complex casin(double_Complex z)
{
  double_Complex i{0, 1};
  return -i * clog(i * z + csqrt({1.0 - z.real * z.real + z.imag * z.imag,
                                   -2.0 * z.real * z.imag}));
}
inline double_Complex catan(double_Complex z)
{
  double_Complex i{0, 1};
  return -i / 2.0 * clog((i - z) / (i + z));
}
inline double_Complex ccosh(double_Complex z)
{
  return {std::cosh(z.real) * std::cos(z.imag), std::sinh(z.real) * std::sin(z.imag)};
}
inline double_Complex csinh(double_Complex z)
{
  return {std::sinh(z.real) * std::cos(z.imag), std::cosh(z.real) * std::sin(z.imag)};
}
inline double_Complex ctanh(double_Complex z) { return csinh(z) / ccosh(z); }
inline double_Complex cacosh(double_Complex z)
{
  return clog(z + csqrt(z * z - 1.0));
}
inline double_Complex casinh(double_Complex z)
{
  return clog(z + csqrt(z * z + 1.0));
}
inline double_Complex catanh(double_Complex z)
{
  return (clog(1.0 + z) - clog(1.0 - z)) / 2.0;
}
inline double         cabs(double_Complex z)
{
  return std::sqrt(z.real * z.real + z.imag * z.imag);
}
inline double         creal(double_Complex z) { return z.real; }
inline double         cimag(double_Complex z) { return z.imag; }
inline double_Complex conj(double_Complex z) { return {z.real, -z.imag}; }

// --- C99 complex math wrappers (float) ---
inline float_Complex csqrtf(float_Complex z)
{
  float r = std::sqrt(z.real * z.real + z.imag * z.imag);
  float re = std::sqrt((r + z.real) / 2.0f);
  float im = (z.imag >= 0 ? 1.0f : -1.0f) * std::sqrt((r - z.real) / 2.0f);
  return {re, im};
}
inline float_Complex cexpf(float_Complex z)
{
  float er = std::exp(z.real);
  return {er * std::cos(z.imag), er * std::sin(z.imag)};
}
inline float_Complex clogf(float_Complex z)
{
  return {std::log(std::sqrt(z.real * z.real + z.imag * z.imag)),
          std::atan2(z.imag, z.real)};
}
inline float_Complex cpowf(float_Complex base, float_Complex exp)
{
  return cexpf(exp * clogf(base));
}
inline float_Complex ccosf(float_Complex z)
{
  return {std::cos(z.real) * std::cosh(z.imag), -std::sin(z.real) * std::sinh(z.imag)};
}
inline float_Complex csinf(float_Complex z)
{
  return {std::sin(z.real) * std::cosh(z.imag), std::cos(z.real) * std::sinh(z.imag)};
}
inline float_Complex ctanf(float_Complex z) { return csinf(z) / ccosf(z); }
inline float_Complex ccoshf(float_Complex z)
{
  return {std::cosh(z.real) * std::cos(z.imag), std::sinh(z.real) * std::sin(z.imag)};
}
inline float_Complex csinhf(float_Complex z)
{
  return {std::sinh(z.real) * std::cos(z.imag), std::cosh(z.real) * std::sin(z.imag)};
}
inline float_Complex ctanhf(float_Complex z) { return csinhf(z) / ccoshf(z); }
inline float         cabsf(float_Complex z)
{
  return std::sqrt(z.real * z.real + z.imag * z.imag);
}
inline float         crealf(float_Complex z) { return z.real; }
inline float         cimagf(float_Complex z) { return z.imag; }
inline float_Complex conjf(float_Complex z) { return {z.real, -z.imag}; }

#endif /* __cplusplus */
#endif /* _MSC_VER */
