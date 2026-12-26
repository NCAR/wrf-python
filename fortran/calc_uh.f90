!##################################################################
!##################################################################
!######                                                      ######
!######                  SUBROUTINE CALC_UH                  ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!
!  Calculates updraft helicity (UH) to detect rotating updrafts.
!  Formula follows Kain et al, 2008, Wea. and Forecasting, 931-952,
!  but this version has controls for the limits of integration
!  uhminhgt to uhmxhgt, in m AGL.  Kain et al used 2000 to 5000 m.
!  Units of UH are m^2/s^2.
!
!  Note here that us and vs are at ARPS scalar points.
!  w is at w-point (scalar pt in horiz, staggered vertical)
!
!  Keith Brewster, CAPS/Univ. of Oklahoma
!  March, 2010

!NCLFORTSTART
SUBROUTINE DCALCUH(nx, ny, nz, nzp1, zp, mapfct, dx, dy, uhmnhgt, uhmxhgt, us, &
                   vs, w, uh, tem1, tem2)

    IMPLICIT NONE

    !f2py threadsafe
    !f2py intent(in,out) :: uh

    INTEGER, INTENT(IN) :: nx, ny, nz, nzp1
    REAL(KIND=8), DIMENSION(nx,ny,nzp1), INTENT(IN)  :: zp
    REAL(KIND=8), DIMENSION(nx,ny), INTENT(IN) :: mapfct
    REAL(KIND=8), INTENT(IN) :: dx, dy
    REAL(KIND=8), INTENT(IN) :: uhmnhgt, uhmxhgt
    REAL(KIND=8), DIMENSION(nx,ny,nz), INTENT(IN)  :: us
    REAL(KIND=8), DIMENSION(nx,ny,nz), INTENT(IN)  :: vs
    REAL(KIND=8), DIMENSION(nx,ny,nzp1), INTENT(IN)  :: w
    REAL(KIND=8), DIMENSION(nx,ny), INTENT(OUT) :: uh
    REAL(KIND=8), DIMENSION(nx,ny,nz), INTENT(INOUT) :: tem1
    REAL(KIND=8), DIMENSION(nx,ny,nz), INTENT(INOUT) :: tem2

!NCLEND

    INTEGER :: i, j, k
    REAL(KIND=8) :: twodx, twody, dvdx, dudy, zbot, ztop

    uh = 0.0
    tem1 = 0.0
    twodx = 2.D0*dx
    twody = 2.D0*dy

    !$OMP PARALLEL

    ! Use the mass-grid form of the map factors in DCOMPUTEABSVORT.
    ! On a conformal grid the curl is m**2 * (d(v/m)/dx - d(u/m)/dy).
    !$OMP DO COLLAPSE(3) PRIVATE(dvdx, dudy) SCHEDULE(runtime)
    DO k=1,nz
        DO j=2,ny-1
            DO i=2,nx-1
                dvdx = (vs(i+1,j,k)/mapfct(i+1,j) - vs(i-1,j,k)/mapfct(i-1,j))/twodx
                dudy = (us(i,j+1,k)/mapfct(i,j+1) - us(i,j-1,k)/mapfct(i,j-1))/twody
                tem1(i,j,k) = 0.5D0*(w(i,j,k) + w(i,j,k+1))*mapfct(i,j)**2*(dvdx - dudy)
                tem2(i,j,k) = 0.5D0*(zp(i,j,k) + zp(i,j,k+1))
            END DO
        END DO
    END DO
    !$OMP END DO

    ! WRF's first staggered level is the terrain. Only integrate updrafts.
    !$OMP DO COLLAPSE(2) PRIVATE(zbot, ztop) SCHEDULE(runtime)
    DO j=2,ny-1
        DO i=2,nx-1
            zbot = zp(i,j,1) + uhmnhgt
            ztop = zp(i,j,1) + uhmxhgt
            IF (layer_integral(zp(i,j,:), w(i,j,:), zbot, ztop) > 0.D0) THEN
                uh(i,j) = layer_integral(tem2(i,j,:), tem1(i,j,:), zbot, ztop)
            END IF
        END DO
    END DO
    !$OMP END DO

    !$OMP END PARALLEL

CONTAINS

    ! Integrate each linear segment over its overlap with the requested
    ! layer. The midpoint value gives the exact trapezoid area, including
    ! when both limits fall between the same pair of levels.
    PURE FUNCTION layer_integral(height, field, bottom, top) RESULT(total)
        REAL(KIND=8), INTENT(IN) :: height(:), field(:), bottom, top
        REAL(KIND=8) :: total, lower, upper, fraction
        INTEGER :: level

        total = 0.D0
        lower = bottom
        DO level=2,SIZE(height)
            upper = MIN(height(level), top)
            ! Extend the end segments to cover the outer half layers.
            IF (level == SIZE(height)) upper = top
            IF (upper <= lower) CYCLE
            fraction = (0.5D0*(lower + upper) - height(level-1)) / &
                       (height(level) - height(level-1))
            total = total + (upper - lower)*(field(level-1) + &
                    fraction*(field(level) - field(level-1)))
            IF (upper >= top) EXIT
            lower = upper
        END DO
    END FUNCTION layer_integral

END SUBROUTINE DCALCUH
