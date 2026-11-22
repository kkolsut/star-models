module const_def
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  real(dp), parameter :: pi = 3.1415926535897932384626433832795d0
  real(dp), parameter :: ln10 = log(10.0d0), iln10 = 1d0/ln10
  real(dp), parameter :: weinberg_theta = 0.22290d0, num_neu_fam = 3.0d0
  real(dp), parameter :: one_third=1d0/3d0, two_thirds=2d0/3d0, one_sixth=1d0/6d0
  real(dp), parameter :: arg_not_provided = -9d99
end module
module neu_def
  use const_def, only: dp
  integer, parameter :: num_neu_types=5, num_neu_rvs=5
  integer, parameter :: pair_neu_type=1, plas_neu_type=2, phot_neu_type=3, brem_neu_type=4, reco_neu_type=5
  real(dp), parameter :: log10Tmin_neu = 7d0, Tmin_neu = 1d7
end module
module math_lib
  use const_def
  interface pow
    module procedure powr, powi
  end interface
  contains
  real(dp) function exp10(x); real(dp) x; exp10=10d0**x; end function
  real(dp) function powr(x,y); real(dp) x,y; powr=x**y; end function
  real(dp) function powi(x,y); real(dp) x; integer y; powi=x**y; end function
  real(dp) function cospi(x); real(dp) x; cospi=cos(pi*x); end function
  real(dp) function sinpi(x); real(dp) x; sinpi=sin(pi*x); end function
end module
module utils_lib
  use const_def
  contains
  subroutine mesa_error(f,l); character(*) f; integer l; stop; end subroutine
  logical function is_bad(x); real(dp) x; is_bad = (x/=x); end function
end module
