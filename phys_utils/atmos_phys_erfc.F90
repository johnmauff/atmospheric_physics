module atmos_phys_erfc
  ! Error function and complementary error function that can be called from
  ! OpenACC device code.
  !
  ! With nvhpc (nvfortran predefines __NVCOMPILER), the host erfc
  ! (shr_spfn_erfc -> derfc -> glibc erfc) and the device erfc (CUDA) are
  ! different implementations and
  ! disagree in the last bits for about half of all arguments, so a scheme
  ! that calls erfc in a GPU kernel could not match its CPU run bit for bit.
  ! atmos_phys_erfc is then a Fortran port of glibc 2.38's __erfc (fdlibm
  ! s_erf.c, sysdeps/ieee754/dbl-64), with explicit parentheses fixing its
  ! evaluation order, so the CPU and the GPU run the same arithmetic. Its
  ! results equal glibc's for |x| < 1.25 and can differ by an ulp above,
  ! where Fortran's exp (nvhpc's, which the GPU matches) replaces glibc's.
  ! Other compilers keep shr_spfn_erfc.
  !
  ! atmos_phys_erf_r8 is the same treatment of glibc 2.38's __erf (the same
  ! fdlibm source): with nvhpc a Fortran port with explicit parentheses, with
  ! other compilers shr_spfn_erf.
  !
  ! fdlibm copyright notice:
  ! Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
  ! Developed at SunPro, a Sun Microsystems, Inc. business.
  ! Permission to use, copy, modify, and distribute this
  ! software is freely granted, provided that this notice
  ! is preserved.

  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: atmos_phys_erfc_r8
  public :: atmos_phys_erf_r8

contains

  function atmos_phys_erfc_r8(x_in) result(res)
    !$acc routine seq
#ifndef __NVCOMPILER
    use shr_spfn_mod, only: shr_spfn_erfc
#else
    use, intrinsic :: iso_fortran_env, only: int64
#endif

    real(kind_phys), intent(in) :: x_in
    real(kind_phys)             :: res

#ifndef __NVCOMPILER
    res = shr_spfn_erfc(x_in)
#else
    real(kind_phys), parameter :: tiny = 1.e-300_kind_phys
    real(kind_phys), parameter :: half = 0.5_kind_phys
    real(kind_phys), parameter :: one  = 1._kind_phys
    real(kind_phys), parameter :: two  = 2._kind_phys
    real(kind_phys), parameter :: erx  = 8.45062911510467529297e-01_kind_phys

    ! |x| < 0.84375
    real(kind_phys), parameter :: pp0 =  1.28379167095512558561e-01_kind_phys
    real(kind_phys), parameter :: pp1 = -3.25042107247001499370e-01_kind_phys
    real(kind_phys), parameter :: pp2 = -2.84817495755985104766e-02_kind_phys
    real(kind_phys), parameter :: pp3 = -5.77027029648944159157e-03_kind_phys
    real(kind_phys), parameter :: pp4 = -2.37630166566501626084e-05_kind_phys
    real(kind_phys), parameter :: qq1 =  3.97917223959155352819e-01_kind_phys
    real(kind_phys), parameter :: qq2 =  6.50222499887672944485e-02_kind_phys
    real(kind_phys), parameter :: qq3 =  5.08130628187576562776e-03_kind_phys
    real(kind_phys), parameter :: qq4 =  1.32494738004321644526e-04_kind_phys
    real(kind_phys), parameter :: qq5 = -3.96022827877536812320e-06_kind_phys
    ! 0.84375 <= |x| < 1.25
    real(kind_phys), parameter :: pa0 = -2.36211856075265944077e-03_kind_phys
    real(kind_phys), parameter :: pa1 =  4.14856118683748331666e-01_kind_phys
    real(kind_phys), parameter :: pa2 = -3.72207876035701323847e-01_kind_phys
    real(kind_phys), parameter :: pa3 =  3.18346619901161753674e-01_kind_phys
    real(kind_phys), parameter :: pa4 = -1.10894694282396677476e-01_kind_phys
    real(kind_phys), parameter :: pa5 =  3.54783043256182359371e-02_kind_phys
    real(kind_phys), parameter :: pa6 = -2.16637559486879084300e-03_kind_phys
    real(kind_phys), parameter :: qa1 =  1.06420880400844228286e-01_kind_phys
    real(kind_phys), parameter :: qa2 =  5.40397917702171048937e-01_kind_phys
    real(kind_phys), parameter :: qa3 =  7.18286544141962662868e-02_kind_phys
    real(kind_phys), parameter :: qa4 =  1.26171219808761642112e-01_kind_phys
    real(kind_phys), parameter :: qa5 =  1.36370839120290507362e-02_kind_phys
    real(kind_phys), parameter :: qa6 =  1.19844998467991074170e-02_kind_phys
    ! 1.25 <= |x| < 1/0.35
    real(kind_phys), parameter :: ra0 = -9.86494403484714822705e-03_kind_phys
    real(kind_phys), parameter :: ra1 = -6.93858572707181764372e-01_kind_phys
    real(kind_phys), parameter :: ra2 = -1.05586262253232909814e+01_kind_phys
    real(kind_phys), parameter :: ra3 = -6.23753324503260060396e+01_kind_phys
    real(kind_phys), parameter :: ra4 = -1.62396669462573470355e+02_kind_phys
    real(kind_phys), parameter :: ra5 = -1.84605092906711035994e+02_kind_phys
    real(kind_phys), parameter :: ra6 = -8.12874355063065934246e+01_kind_phys
    real(kind_phys), parameter :: ra7 = -9.81432934416914548592e+00_kind_phys
    real(kind_phys), parameter :: sa1 =  1.96512716674392571292e+01_kind_phys
    real(kind_phys), parameter :: sa2 =  1.37657754143519042600e+02_kind_phys
    real(kind_phys), parameter :: sa3 =  4.34565877475229228821e+02_kind_phys
    real(kind_phys), parameter :: sa4 =  6.45387271733267880336e+02_kind_phys
    real(kind_phys), parameter :: sa5 =  4.29008140027567833386e+02_kind_phys
    real(kind_phys), parameter :: sa6 =  1.08635005541779435134e+02_kind_phys
    real(kind_phys), parameter :: sa7 =  6.57024977031928170135e+00_kind_phys
    real(kind_phys), parameter :: sa8 = -6.04244152148580987438e-02_kind_phys
    ! 1/0.35 <= |x| < 28
    real(kind_phys), parameter :: rb0 = -9.86494292470009928597e-03_kind_phys
    real(kind_phys), parameter :: rb1 = -7.99283237680523006574e-01_kind_phys
    real(kind_phys), parameter :: rb2 = -1.77579549177547519889e+01_kind_phys
    real(kind_phys), parameter :: rb3 = -1.60636384855821916062e+02_kind_phys
    real(kind_phys), parameter :: rb4 = -6.37566443368389627722e+02_kind_phys
    real(kind_phys), parameter :: rb5 = -1.02509513161107724954e+03_kind_phys
    real(kind_phys), parameter :: rb6 = -4.83519191608651397019e+02_kind_phys
    real(kind_phys), parameter :: sb1 =  3.03380607434824582924e+01_kind_phys
    real(kind_phys), parameter :: sb2 =  3.25792512996573918826e+02_kind_phys
    real(kind_phys), parameter :: sb3 =  1.53672958608443695994e+03_kind_phys
    real(kind_phys), parameter :: sb4 =  3.19985821950859553908e+03_kind_phys
    real(kind_phys), parameter :: sb5 =  2.55305040643316442583e+03_kind_phys
    real(kind_phys), parameter :: sb6 =  4.74528541206955367215e+02_kind_phys
    real(kind_phys), parameter :: sb7 = -2.24409524465858183362e+01_kind_phys

    ! glibc tests the high 32 bits of x; these are the same tests on |x|:
    ! 0x3c700000 = 2**-56, 0x3feb0000 = 0.84375, 0x3fd00000 = 0.25,
    ! 0x3ff40000 = 1.25, 0x4006DB6D = 2.8571414947509766 (~1/0.35),
    ! 0x40180000 = 6, 0x403c0000 = 28.
    real(kind_phys), parameter :: x_2m56 = 1.3877787807814457e-17_kind_phys
    real(kind_phys), parameter :: x_rb   = 2.8571414947509766_kind_phys
    ! Clears the low 32 bits of a double (glibc's SET_LOW_WORD (z, 0)).
    integer(int64), parameter :: high_word_mask = -4294967296_int64

    real(kind_phys) :: x, ax, z, z2, z4, r, s, y, s2, s4, s6, s8
    real(kind_phys) :: r1, r2, s1, s3, p1, p2, p3, q1, q2, q3, pp, qq
    real(kind_phys) :: rr1, rr2, rr3, rr4, ss1, ss2, ss3, ss4, rr, ss

    x  = x_in
    ax = abs(x)
    if (x /= x) then                       ! erfc(nan) = nan
      res = x + x
    else if (ax < 0.84375_kind_phys) then  ! |x| < 0.84375
      if (ax < x_2m56) then
        res = one - x
      else
        z  = x * x
        r1 = pp0 + (z * pp1)
        z2 = z * z
        r2 = pp2 + (z * pp3)
        z4 = z2 * z2
        s1 = one + (z * qq1)
        s2 = qq2 + (z * qq3)
        s3 = qq4 + (z * qq5)
        r  = (r1 + (z2 * r2)) + (z4 * pp4)
        s  = (s1 + (z2 * s2)) + (z4 * s3)
        y  = r / s
        if (x < 0.25_kind_phys) then
          res = one - (x + (x * y))
        else
          r   = x * y
          r   = r + (x - half)
          res = half - r
        end if
      end if
    else if (ax < 1.25_kind_phys) then     ! 0.84375 <= |x| < 1.25
      s  = ax - one
      p1 = pa0 + (s * pa1)
      s2 = s * s
      q1 = one + (s * qa1)
      s4 = s2 * s2
      p2 = pa2 + (s * pa3)
      s6 = s4 * s2
      q2 = qa2 + (s * qa3)
      p3 = pa4 + (s * pa5)
      q3 = qa4 + (s * qa5)
      pp = ((p1 + (s2 * p2)) + (s4 * p3)) + (s6 * pa6)
      qq = ((q1 + (s2 * q2)) + (s4 * q3)) + (s6 * qa6)
      if (x > 0._kind_phys) then
        z   = one - erx
        res = z - (pp / qq)
      else
        z   = erx + (pp / qq)
        res = one + z
      end if
    else if (ax < 28._kind_phys) then      ! 1.25 <= |x| < 28
      s = one / (ax * ax)
      if (ax < x_rb) then                  ! |x| < 1/0.35
        rr1 = ra0 + (s * ra1)
        s2  = s * s
        ss1 = one + (s * sa1)
        s4  = s2 * s2
        rr2 = ra2 + (s * ra3)
        s6  = s4 * s2
        ss2 = sa2 + (s * sa3)
        s8  = s4 * s4
        rr3 = ra4 + (s * ra5)
        ss3 = sa4 + (s * sa5)
        rr4 = ra6 + (s * ra7)
        ss4 = sa6 + (s * sa7)
        rr  = ((rr1 + (s2 * rr2)) + (s4 * rr3)) + (s6 * rr4)
        ss  = (((ss1 + (s2 * ss2)) + (s4 * ss3)) + (s6 * ss4)) + (s8 * sa8)
      else if (x <= -6._kind_phys) then    ! x <= -6
        res = two - tiny
        return
      else                                 ! |x| >= 1/0.35
        rr1 = rb0 + (s * rb1)
        s2  = s * s
        ss1 = one + (s * sb1)
        s4  = s2 * s2
        rr2 = rb2 + (s * rb3)
        s6  = s4 * s2
        ss2 = sb2 + (s * sb3)
        rr3 = rb4 + (s * rb5)
        ss3 = sb4 + (s * sb5)
        ss4 = sb6 + (s * sb7)
        rr  = ((rr1 + (s2 * rr2)) + (s4 * rr3)) + (s6 * rb6)
        ss  = ((ss1 + (s2 * ss2)) + (s4 * ss3)) + (s6 * ss4)
      end if
      z = transfer(iand(transfer(ax, 0_int64), high_word_mask), ax)
      r = exp(((-z) * z) - 0.5625_kind_phys) * &
          exp(((z - ax) * (z + ax)) + (rr / ss))
      if (x > 0._kind_phys) then
        res = r / ax
      else
        res = two - (r / ax)
      end if
    else                                   ! |x| >= 28 (and +-inf)
      if (x > 0._kind_phys) then
        res = 0._kind_phys
      else
        res = two - tiny
      end if
    end if
#endif

  end function atmos_phys_erfc_r8

  function atmos_phys_erf_r8(x_in) result(res)
    !$acc routine seq
#ifndef __NVCOMPILER
    use shr_spfn_mod, only: shr_spfn_erf
#else
    use, intrinsic :: iso_fortran_env, only: int64
#endif

    real(kind_phys), intent(in) :: x_in
    real(kind_phys)             :: res

#ifndef __NVCOMPILER
    res = shr_spfn_erf(x_in)
#else
    real(kind_phys), parameter :: tiny = 1.e-300_kind_phys
    real(kind_phys), parameter :: one  = 1._kind_phys
    real(kind_phys), parameter :: erx  = 8.45062911510467529297e-01_kind_phys
    real(kind_phys), parameter :: efx  = 1.28379167095512586316e-01_kind_phys

    ! |x| < 0.84375
    real(kind_phys), parameter :: pp0 =  1.28379167095512558561e-01_kind_phys
    real(kind_phys), parameter :: pp1 = -3.25042107247001499370e-01_kind_phys
    real(kind_phys), parameter :: pp2 = -2.84817495755985104766e-02_kind_phys
    real(kind_phys), parameter :: pp3 = -5.77027029648944159157e-03_kind_phys
    real(kind_phys), parameter :: pp4 = -2.37630166566501626084e-05_kind_phys
    real(kind_phys), parameter :: qq1 =  3.97917223959155352819e-01_kind_phys
    real(kind_phys), parameter :: qq2 =  6.50222499887672944485e-02_kind_phys
    real(kind_phys), parameter :: qq3 =  5.08130628187576562776e-03_kind_phys
    real(kind_phys), parameter :: qq4 =  1.32494738004321644526e-04_kind_phys
    real(kind_phys), parameter :: qq5 = -3.96022827877536812320e-06_kind_phys
    ! 0.84375 <= |x| < 1.25
    real(kind_phys), parameter :: pa0 = -2.36211856075265944077e-03_kind_phys
    real(kind_phys), parameter :: pa1 =  4.14856118683748331666e-01_kind_phys
    real(kind_phys), parameter :: pa2 = -3.72207876035701323847e-01_kind_phys
    real(kind_phys), parameter :: pa3 =  3.18346619901161753674e-01_kind_phys
    real(kind_phys), parameter :: pa4 = -1.10894694282396677476e-01_kind_phys
    real(kind_phys), parameter :: pa5 =  3.54783043256182359371e-02_kind_phys
    real(kind_phys), parameter :: pa6 = -2.16637559486879084300e-03_kind_phys
    real(kind_phys), parameter :: qa1 =  1.06420880400844228286e-01_kind_phys
    real(kind_phys), parameter :: qa2 =  5.40397917702171048937e-01_kind_phys
    real(kind_phys), parameter :: qa3 =  7.18286544141962662868e-02_kind_phys
    real(kind_phys), parameter :: qa4 =  1.26171219808761642112e-01_kind_phys
    real(kind_phys), parameter :: qa5 =  1.36370839120290507362e-02_kind_phys
    real(kind_phys), parameter :: qa6 =  1.19844998467991074170e-02_kind_phys
    ! 1.25 <= |x| < 1/0.35
    real(kind_phys), parameter :: ra0 = -9.86494403484714822705e-03_kind_phys
    real(kind_phys), parameter :: ra1 = -6.93858572707181764372e-01_kind_phys
    real(kind_phys), parameter :: ra2 = -1.05586262253232909814e+01_kind_phys
    real(kind_phys), parameter :: ra3 = -6.23753324503260060396e+01_kind_phys
    real(kind_phys), parameter :: ra4 = -1.62396669462573470355e+02_kind_phys
    real(kind_phys), parameter :: ra5 = -1.84605092906711035994e+02_kind_phys
    real(kind_phys), parameter :: ra6 = -8.12874355063065934246e+01_kind_phys
    real(kind_phys), parameter :: ra7 = -9.81432934416914548592e+00_kind_phys
    real(kind_phys), parameter :: sa1 =  1.96512716674392571292e+01_kind_phys
    real(kind_phys), parameter :: sa2 =  1.37657754143519042600e+02_kind_phys
    real(kind_phys), parameter :: sa3 =  4.34565877475229228821e+02_kind_phys
    real(kind_phys), parameter :: sa4 =  6.45387271733267880336e+02_kind_phys
    real(kind_phys), parameter :: sa5 =  4.29008140027567833386e+02_kind_phys
    real(kind_phys), parameter :: sa6 =  1.08635005541779435134e+02_kind_phys
    real(kind_phys), parameter :: sa7 =  6.57024977031928170135e+00_kind_phys
    real(kind_phys), parameter :: sa8 = -6.04244152148580987438e-02_kind_phys
    ! 1/0.35 <= |x| < 6
    real(kind_phys), parameter :: rb0 = -9.86494292470009928597e-03_kind_phys
    real(kind_phys), parameter :: rb1 = -7.99283237680523006574e-01_kind_phys
    real(kind_phys), parameter :: rb2 = -1.77579549177547519889e+01_kind_phys
    real(kind_phys), parameter :: rb3 = -1.60636384855821916062e+02_kind_phys
    real(kind_phys), parameter :: rb4 = -6.37566443368389627722e+02_kind_phys
    real(kind_phys), parameter :: rb5 = -1.02509513161107724954e+03_kind_phys
    real(kind_phys), parameter :: rb6 = -4.83519191608651397019e+02_kind_phys
    real(kind_phys), parameter :: sb1 =  3.03380607434824582924e+01_kind_phys
    real(kind_phys), parameter :: sb2 =  3.25792512996573918826e+02_kind_phys
    real(kind_phys), parameter :: sb3 =  1.53672958608443695994e+03_kind_phys
    real(kind_phys), parameter :: sb4 =  3.19985821950859553908e+03_kind_phys
    real(kind_phys), parameter :: sb5 =  2.55305040643316442583e+03_kind_phys
    real(kind_phys), parameter :: sb6 =  4.74528541206955367215e+02_kind_phys
    real(kind_phys), parameter :: sb7 = -2.24409524465858183362e+01_kind_phys

    ! glibc tests the high 32 bits of x; these are the same tests on |x|:
    ! 0x00800000 = 2.848094538889218e-306, 0x3e300000 = 2**-28,
    ! 0x3feb0000 = 0.84375, 0x3ff40000 = 1.25,
    ! 0x4006DB6E = 2.8571434020996094 (~1/0.35; erfc tests 0x4006DB6D), 0x40180000 = 6.
    real(kind_phys), parameter :: x_uflow = 2.848094538889218e-306_kind_phys
    real(kind_phys), parameter :: x_2m28  = 3.725290298461914e-09_kind_phys
    real(kind_phys), parameter :: x_rb    = 2.8571434020996094_kind_phys
    ! Clears the low 32 bits of a double (glibc's SET_LOW_WORD (z, 0)).
    integer(int64), parameter :: high_word_mask = -4294967296_int64

    real(kind_phys) :: x, ax, z, z2, z4, r, s, y, s2, s4, s6, s8
    real(kind_phys) :: r1, r2, s1, s3, p1, p2, p3, q1, q2, q3, pp, qq
    real(kind_phys) :: rr1, rr2, rr3, rr4, ss1, ss2, ss3, ss4, rr, ss

    x  = x_in
    ax = abs(x)
    if (x /= x) then                       ! erf(nan) = nan
      res = x + x
    else if (ax < 0.84375_kind_phys) then  ! |x| < 0.84375
      if (ax < x_2m28) then
        if (ax < x_uflow) then             ! avoid spurious underflow
          res = 0.0625_kind_phys * ((16._kind_phys * x) + ((16._kind_phys * efx) * x))
        else
          res = x + (efx * x)
        end if
      else
        z  = x * x
        r1 = pp0 + (z * pp1)
        z2 = z * z
        r2 = pp2 + (z * pp3)
        z4 = z2 * z2
        s1 = one + (z * qq1)
        s2 = qq2 + (z * qq3)
        s3 = qq4 + (z * qq5)
        r  = (r1 + (z2 * r2)) + (z4 * pp4)
        s  = (s1 + (z2 * s2)) + (z4 * s3)
        y  = r / s
        res = x + (x * y)
      end if
    else if (ax < 1.25_kind_phys) then     ! 0.84375 <= |x| < 1.25
      s  = ax - one
      p1 = pa0 + (s * pa1)
      s2 = s * s
      q1 = one + (s * qa1)
      s4 = s2 * s2
      p2 = pa2 + (s * pa3)
      s6 = s4 * s2
      q2 = qa2 + (s * qa3)
      p3 = pa4 + (s * pa5)
      q3 = qa4 + (s * qa5)
      pp = ((p1 + (s2 * p2)) + (s4 * p3)) + (s6 * pa6)
      qq = ((q1 + (s2 * q2)) + (s4 * q3)) + (s6 * qa6)
      if (x >= 0._kind_phys) then
        res = erx + (pp / qq)
      else
        res = (-erx) - (pp / qq)
      end if
    else if (ax >= 6._kind_phys) then      ! |x| >= 6 (and +-inf)
      if (x >= 0._kind_phys) then
        res = one - tiny
      else
        res = tiny - one
      end if
    else                                   ! 1.25 <= |x| < 6
      s = one / (ax * ax)
      if (ax < x_rb) then                  ! |x| < 1/0.35
        rr1 = ra0 + (s * ra1)
        s2  = s * s
        ss1 = one + (s * sa1)
        s4  = s2 * s2
        rr2 = ra2 + (s * ra3)
        s6  = s4 * s2
        ss2 = sa2 + (s * sa3)
        s8  = s4 * s4
        rr3 = ra4 + (s * ra5)
        ss3 = sa4 + (s * sa5)
        rr4 = ra6 + (s * ra7)
        ss4 = sa6 + (s * sa7)
        rr  = ((rr1 + (s2 * rr2)) + (s4 * rr3)) + (s6 * rr4)
        ss  = (((ss1 + (s2 * ss2)) + (s4 * ss3)) + (s6 * ss4)) + (s8 * sa8)
      else                                 ! |x| >= 1/0.35
        rr1 = rb0 + (s * rb1)
        s2  = s * s
        ss1 = one + (s * sb1)
        s4  = s2 * s2
        rr2 = rb2 + (s * rb3)
        s6  = s4 * s2
        ss2 = sb2 + (s * sb3)
        rr3 = rb4 + (s * rb5)
        ss3 = sb4 + (s * sb5)
        ss4 = sb6 + (s * sb7)
        rr  = ((rr1 + (s2 * rr2)) + (s4 * rr3)) + (s6 * rb6)
        ss  = ((ss1 + (s2 * ss2)) + (s4 * ss3)) + (s6 * ss4)
      end if
      z = transfer(iand(transfer(ax, 0_int64), high_word_mask), ax)
      r = exp(((-z) * z) - 0.5625_kind_phys) * &
          exp(((z - ax) * (z + ax)) + (rr / ss))
      if (x >= 0._kind_phys) then
        res = one - (r / ax)
      else
        res = (r / ax) - one
      end if
    end if
#endif

  end function atmos_phys_erf_r8

end module atmos_phys_erfc
