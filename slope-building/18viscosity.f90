      subroutine viscosity(ntotal,itype,x,rho,eta,G,miu)

!c----------------------------------------------------------------------
!c   Subroutine to define the fluid particle viscosity
!
!c     ntotal  : Number of particles                                 [in]
!c     itype    : Type of particle                                   [in]
!c     x       : Coordinates of all particles                        [in]
!c     rho     : Density                                             [in]
!c     eta     : Dynamic viscosity                                  [out]

      implicit none
      include 'param.inc'
!     shear modulus  : G
!     Poisson's ratio   : miu
      double precision G, miu
      integer ntotal,i,itype(maxn)
      double precision x(dim,maxn),rho(maxn),eta(maxn)

      do i=1,ntotal
        if (abs(itype(i))==1) then
          eta(i)=0
        else if (abs(itype(i))==2) then
          eta(i)=0.001
          else if (abs(itype(i))==3) then!
          G = 20.6e6
        endif
      enddo

      end
