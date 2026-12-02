
!========================================================================
!
!                          T o m o f a s t - x
!                        -----------------------
!
!           Authors: Vitaliy Ogarko, Jeremie Giraud, Roland Martin.
!
!               (c) 2021 The University of Western Australia.
!
! The full text of the license is available in file "LICENSE".
!
!========================================================================

module gravity_field

  use global_typedefs, only: CUSTOM_REAL, SIZE_REAL, PI
  use mpi_tools, only: exit_MPI
  use grid

  implicit none

  private

  ! Gravitational constant (SI units), the 2022 CODATA recommended value.
  real(kind=CUSTOM_REAL), parameter :: G_grav = 6.67430e-11_CUSTOM_REAL

  public :: graviprism_full
  public :: graviprism_z
  public :: gradiprism_full
  public :: gradiprism_zz

contains

!==========================================================================================
! Safe evaluation of log(x + r), where r = sqrt(x^2 + y^2 + z^2).
!
! For x < 0 the sum x + r suffers from cancellation, and it vanishes when y = z = 0,
! i.e., when the data point lies on the line of a prism edge. We then use the identity
!   log(x + r) = log((y^2 + z^2) / (r - x)),
! and for y^2 + z^2 = 0 we return its finite part, -log(-2 x). The omitted part, log(y^2 + z^2),
! does not contribute to the field of the prism: in the gravity formulas it is multiplied by zero,
! and in the gravity gradient formulas it cancels between the two prism corners lying on that line
! (unless the data point lies on the prism edge itself, where the gradient is singular).
!
! After Fukushima (2020), Geophys. J. Int. 222, 1898-1908, as implemented in the Choclo library
! (Fatiando a Terra), function _safe_log.
!==========================================================================================
pure function safe_log(x, y, z, r) result(res)
  double precision, intent(in) :: x, y, z, r
  double precision :: res
  double precision :: s

  if (r == 0.d0) then
    res = 0.d0
  else if (x < 0.d0) then
    s = y**2 + z**2
    if (s == 0.d0) then
      res = -log(-2.d0 * x)
    else
      res = log(s / (r - x))
    endif
  else
    res = log(x + r)
  endif

end function safe_log

!==========================================================================================
! Compute all components of gravity field.
! Surface topography is included and taken into account in the calculations.
! IMPORTANT: We purposely do all the calculations for "integral_computed" in double precision below,
! for accuracy reasons, and then convert the result back to single precision at the endif needed.
!
! Formula: Blakely (1995), Eq. (9.3), Z axis positive down.
!
! NOTE on the arctangent branch.
! The term z * arctan(x y / (z R)) of Eq. (9.3) must be evaluated with the principal value of
! the arctangent, in (-pi/2, pi/2): only then the antiderivative is continuous over the prism,
! and the formula holds for any data location (above, below, beside or inside the prism).
! Blakely's subroutine GBOX (B.6) instead uses atan2(x y, z R) shifted to [0, 2 pi), which is
! correct only for data located above the prism: for data below the prism and inside its
! horizontal footprint it adds a constant 4 pi G (Z2 - Z1) to the kernel.
! As the arctangent is odd, z * arctan(x y / (z R)) = |z| * arctan(x y / (|z| R)), so we use
! atan2 with a non-negative second argument: this gives the principal value, with no division,
! and it is well defined when the data lie in the plane of a prism face (z = 0).
! The same applies to the X and Y components, with the axes permuted.
!
! NOTE on the logarithms.
! They are evaluated with the function safe_log, so that the data can be located anywhere,
! including in the plane of a prism face and on the line of a prism edge.
! The gravity field is finite and continuous everywhere, also on the prism edges and vertices.
!==========================================================================================
subroutine graviprism_full(nelements, grid, Xdata, Ydata, Zdata, LineX, LineY, LineZ, myrank)
  integer, intent(in) :: nelements
  type(t_grid), intent(in) :: grid
  real(kind=CUSTOM_REAL), intent(in) :: Xdata, Ydata, Zdata
  ! Not used (kept for interface compatibility).
  integer, intent(in) :: myrank

  real(kind=CUSTOM_REAL), intent(out) :: LineX(nelements)
  real(kind=CUSTOM_REAL), intent(out) :: LineY(nelements)
  real(kind=CUSTOM_REAL), intent(out) :: LineZ(nelements)

  ! Local variables.
  double precision, parameter, dimension(2) :: signo = (/-1.0d0, 1.0d0/)

  double precision :: XX(2), YY(2), ZZ(2)
  double precision :: arg1, arg2, arg3, arg4, arg5, arg6
  double precision :: gx, gy, gz
  double precision :: dmu, Rs
  integer :: i, k, l, m

  do i = 1, nelements

    XX(1) = dble(Xdata - grid%X1(i))
    XX(2) = dble(Xdata - grid%X2(i))
    YY(1) = dble(Ydata - grid%Y1(i))
    YY(2) = dble(Ydata - grid%Y2(i))
    ZZ(1) = dble(Zdata - grid%Z1(i))
    ZZ(2) = dble(Zdata - grid%Z2(i))

    gx = 0.d0
    gy = 0.d0
    gz = 0.d0

    do K = 1, 2
      do L = 1, 2
        do M = 1, 2
          dmu = signo(K) * signo(L) * signo(M)

          Rs = sqrt(XX(K)**2 + YY(L)**2 + ZZ(M)**2)

          ! Principal value of the arctangent (see the note in the subroutine header).
          arg1 = atan2(YY(L) * ZZ(M), abs(XX(K)) * Rs)
          arg2 = atan2(XX(K) * ZZ(M), abs(YY(L)) * Rs)
          arg3 = atan2(XX(K) * YY(L), abs(ZZ(M)) * Rs)

          ! log(Rs + XX), log(Rs + YY) and log(Rs + ZZ).
          arg4 = safe_log(XX(K), YY(L), ZZ(M), Rs)
          arg5 = safe_log(YY(L), XX(K), ZZ(M), Rs)
          arg6 = safe_log(ZZ(M), XX(K), YY(L), Rs)

          gx = gx + dmu * (abs(XX(K)) * arg1 - YY(L) * arg6 - ZZ(M) * arg5)
          gy = gy + dmu * (abs(YY(L)) * arg2 - ZZ(M) * arg4 - XX(K) * arg6)
          gz = gz + dmu * (abs(ZZ(M)) * arg3 - XX(K) * arg5 - YY(L) * arg4)
        enddo
      enddo
    enddo

    ! Store element in full matrix line
    LineX(i) = real(G_grav * gx, CUSTOM_REAL)
    LineY(i) = real(G_grav * gy, CUSTOM_REAL)
    LineZ(i) = real(G_grav * gz, CUSTOM_REAL)
  enddo

end subroutine graviprism_full

!==========================================================================================
! Compute Z-components of gravity field (a reduced version of graviprism_full).
! Valid for any data location, including below the prism (see the notes in graviprism_full).
!==========================================================================================
subroutine graviprism_z(nelements, grid, Xdata, Ydata, Zdata, LineZ, myrank)
  integer, intent(in) :: nelements
  type(t_grid), intent(in) :: grid
  real(kind=CUSTOM_REAL), intent(in) :: Xdata, Ydata, Zdata
  ! Not used (kept for interface compatibility).
  integer, intent(in) :: myrank

  real(kind=CUSTOM_REAL), intent(out) :: LineZ(nelements)

  ! Local variables.
  double precision, parameter, dimension(2) :: signo = (/-1.0d0, 1.0d0/)

  double precision :: XX(2), YY(2), ZZ(2)
  double precision :: arg3, arg4, arg5
  double precision :: gz
  double precision :: dmu, Rs
  integer :: i, k, l, m

  do i = 1, nelements

    XX(1) = dble(Xdata - grid%X1(i))
    XX(2) = dble(Xdata - grid%X2(i))
    YY(1) = dble(Ydata - grid%Y1(i))
    YY(2) = dble(Ydata - grid%Y2(i))
    ZZ(1) = dble(Zdata - grid%Z1(i))
    ZZ(2) = dble(Zdata - grid%Z2(i))

    gz = 0.d0

    do K = 1, 2
      do L = 1, 2
        do M = 1, 2
          dmu = signo(K) * signo(L) * signo(M)

          Rs = sqrt(XX(K)**2 + YY(L)**2 + ZZ(M)**2)

          ! Principal value of the arctangent (see the note in graviprism_full).
          arg3 = atan2(XX(K) * YY(L), abs(ZZ(M)) * Rs)

          ! log(Rs + XX) and log(Rs + YY).
          arg4 = safe_log(XX(K), YY(L), ZZ(M), Rs)
          arg5 = safe_log(YY(L), XX(K), ZZ(M), Rs)

          gz = gz + dmu * (abs(ZZ(M)) * arg3 - XX(K) * arg5 - YY(L) * arg4)
        enddo
      enddo
    enddo

    ! Store element in full matrix line
    LineZ(i) = real(G_grav * gz, CUSTOM_REAL)
  enddo

end subroutine graviprism_z

!==============================================================================================
! Compute the full gravity tensor required for gravity gradiometry
! Code adapted from matlab code provided in the paper Computation of the gravity field and
! its gradient: Some applications by Dubey and Tiwari in 2015.
! Expected units/conventions:
!   distance unit: meters
!   Z axis convention: positive down
!   density: kg/m3
!   output unit: m s-2 m-1
!
! NOTE on the arctangent branch of the ZZ component.
! The ZZ term is -arctan(x y / (z R)), with the principal value of the arctangent, in (-pi/2, pi/2).
! Using atan2(x y, z R) shifted to [0, 2 pi) instead is correct for data located outside the prism,
! but adds 4 pi G to the kernel for data located inside the prism.
! For data lying exactly in the plane of the top or bottom face (z = 0), where the ZZ component is
! discontinuous inside the horizontal footprint of the prism, we take the limit from outside the prism.
!
! NOTE on the logarithms (XY, YZ and ZX components).
! They are evaluated with the function safe_log, so that the data can be located in the plane of
! a prism face or on the line of a prism edge outside the prism.
! On the edges and vertices of the prism itself the gravity gradient is singular: the code stops there.
!==============================================================================================
subroutine gradiprism_full(nelements, grid, Xdata, Ydata, Zdata, LineXX, LineYY, LineZZ, LineXY, LineYZ, LineZX, myrank)
  integer, intent(in) :: nelements
  type(t_grid), intent(in) :: grid
  real(kind=CUSTOM_REAL), intent(in) :: Xdata, Ydata, Zdata
  integer, intent(in) :: myrank

  real(kind=CUSTOM_REAL), intent(out) :: LineXX(nelements)
  real(kind=CUSTOM_REAL), intent(out) :: LineYY(nelements)
  real(kind=CUSTOM_REAL), intent(out) :: LineZZ(nelements)
  real(kind=CUSTOM_REAL), intent(out) :: LineXY(nelements)
  real(kind=CUSTOM_REAL), intent(out) :: LineYZ(nelements)
  real(kind=CUSTOM_REAL), intent(out) :: LineZX(nelements)

  ! Local variables.
  double precision, parameter :: twopi = 2.d0 * pi
  double precision, parameter, dimension(2) :: signo = (/-1.0d0, 1.0d0/)

  double precision :: XX(2), YY(2), ZZ(2)
  double precision :: vxx, vxy, vyy, vzx, vyz, vzz
  double precision :: gxx, gxy, gyy, gzx, gyz, gzz
  double precision :: dmu, Rs, sz
  logical :: on_x, on_y, on_z, in_x, in_y, in_z
  integer :: i, k, l, m

  do i = 1, nelements

    XX(1) = dble(Xdata - grid%X1(i))
    XX(2) = dble(Xdata - grid%X2(i))
    YY(1) = dble(Ydata - grid%Y1(i))
    YY(2) = dble(Ydata - grid%Y2(i))
    ZZ(1) = -dble(Zdata - grid%Z1(i))
    ZZ(2) = -dble(Zdata - grid%Z2(i))

    ! Check if the data point lies on an edge (or a vertex) of the prism, where the gradient is singular:
    ! it is then in the planes of two (or three) pairs of faces, and within the prism extent along the remaining axis.
    on_x = (XX(1) == 0.d0 .or. XX(2) == 0.d0)
    on_y = (YY(1) == 0.d0 .or. YY(2) == 0.d0)
    on_z = (ZZ(1) == 0.d0 .or. ZZ(2) == 0.d0)
    in_x = (XX(1) >= 0.d0 .and. XX(2) <= 0.d0)
    in_y = (YY(1) >= 0.d0 .and. YY(2) <= 0.d0)
    in_z = (ZZ(1) <= 0.d0 .and. ZZ(2) >= 0.d0)

    if ((on_x .and. on_y .and. in_z) .or. (on_x .and. on_z .and. in_y) .or. (on_y .and. on_z .and. in_x)) then
      call exit_MPI("Data point lies on an edge of a model cell, where the gravity gradient is singular. "// &
                    "Adjust the model grid!", myrank, 0)
    endif

    gxx = 0.d0
    gxy = 0.d0
    gyy = 0.d0
    gzx = 0.d0
    gyz = 0.d0
    gzz = 0.d0

    do K = 1, 2
      do L = 1, 2
        do M = 1, 2
          dmu = signo(K) * signo(L) * signo(M)

          Rs = sqrt(XX(K)**2 + YY(L)**2 + ZZ(M)**2)

          vxx = atan2(XX(K) * YY(L), XX(K)**2 + Rs * ZZ(M) + ZZ(M)**2)
          vyy = atan2(XX(K) * YY(L), Rs**2 + Rs * ZZ(M) - XX(K)**2)

          if (vxx < 0) then
            vxx = vxx + twopi
          endif
          if (vyy < 0) then
            vyy = vyy + twopi
          endif

          ! Sign of z. For data in the plane of a horizontal face (z = 0) take the limit from outside the prism.
          if (ZZ(M) > 0.d0) then
            sz = 1.d0
          else if (ZZ(M) < 0.d0) then
            sz = -1.d0
          else
            sz = -signo(M)
          endif

          ! Principal value of the arctangent (see the note in the subroutine header).
          vzz = -sz * atan2(XX(K) * YY(L), Rs * abs(ZZ(M)))

          ! Note: 0.5 * log((Rs - YY) / (Rs + YY)) = -log(Rs + YY) + 0.5 * log(XX**2 + ZZ**2),
          ! where the last term does not depend on YY and so cancels in the sum over the prism corners.
          ! The same applies to the YZ component, with XX and YY swapped.
          vxy = safe_log(ZZ(M), XX(K), YY(L), Rs)
          vzx = -safe_log(YY(L), XX(K), ZZ(M), Rs)
          vyz = -safe_log(XX(K), YY(L), ZZ(M), Rs)

          gxx = gxx + dmu * vxx
          gyy = gyy + dmu * vyy
          gzz = gzz + dmu * vzz
          gxy = gxy + dmu * vxy
          gyz = gyz + dmu * vyz
          gzx = gzx + dmu * vzx
        enddo
      enddo
    enddo

    ! Store element in full matrix line
    LineXX(i) = real(G_grav * gxx, CUSTOM_REAL)
    LineXY(i) = real(G_grav * gxy, CUSTOM_REAL)
    LineYY(i) = real(G_grav * gyy, CUSTOM_REAL)
    LineZX(i) = real(G_grav * gzx, CUSTOM_REAL)
    LineYZ(i) = real(G_grav * gyz, CUSTOM_REAL)
    LineZZ(i) = real(G_grav * gzz, CUSTOM_REAL)
  enddo

end subroutine gradiprism_full

!==========================================================================================
! Reduced version of gradiprism_full
! Valid for data located outside or inside the prism (see the note in gradiprism_full).
! Note: unlike gradiprism_full, there is no check for data lying on the horizontal edges or
! vertices of the prism, where the ZZ component is singular.
!==========================================================================================
subroutine gradiprism_zz(nelements, grid, Xdata, Ydata, Zdata, LineZZ)
  integer, intent(in) :: nelements
  type(t_grid), intent(in) :: grid
  real(kind=CUSTOM_REAL), intent(in) :: Xdata, Ydata, Zdata

  real(kind=CUSTOM_REAL), intent(out) :: LineZZ(nelements)

  ! Local variables.
  double precision, parameter, dimension(2) :: signo = (/-1.0d0, 1.0d0/)

  double precision :: XX(2), YY(2), ZZ(2)
  double precision :: vzz
  double precision :: gzz
  double precision :: dmu, Rs, sz
  integer :: i, k, l, m

  do i = 1, nelements

    XX(1) = dble(Xdata - grid%X1(i))
    XX(2) = dble(Xdata - grid%X2(i))
    YY(1) = dble(Ydata - grid%Y1(i))
    YY(2) = dble(Ydata - grid%Y2(i))
    ZZ(1) = -dble(Zdata - grid%Z1(i))
    ZZ(2) = -dble(Zdata - grid%Z2(i))

    gzz = 0.d0

    do K = 1, 2
      do L = 1, 2
        do M = 1, 2
          dmu = signo(K) * signo(L) * signo(M)

          Rs = sqrt(XX(K)**2 + YY(L)**2 + ZZ(M)**2)

          ! Sign of z. For data in the plane of a horizontal face (z = 0) take the limit from outside the prism.
          if (ZZ(M) > 0.d0) then
            sz = 1.d0
          else if (ZZ(M) < 0.d0) then
            sz = -1.d0
          else
            sz = -signo(M)
          endif

          ! Principal value of the arctangent (see the note in gradiprism_full).
          vzz = -sz * atan2(XX(K) * YY(L), Rs * abs(ZZ(M)))

          gzz = gzz + dmu * vzz
        enddo
      enddo
    enddo

    ! Store element in full matrix line
    LineZZ(i) = real(G_grav * gzz, CUSTOM_REAL)
  enddo

end subroutine gradiprism_zz

end module gravity_field
