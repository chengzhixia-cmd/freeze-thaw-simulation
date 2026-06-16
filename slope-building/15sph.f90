    program SPH
!c----------------------------------------------------------------------
!c     This is a three dimensional SPH code. the followings are the
!c     basic parameters needed in this codeor calculated by this code
!
!c     mass-- mass of particles                                      [in]
!c     ntotal-- total particle number ues                            [in]
!c     dt--- Time step used in the time integration                  [in]
!c     itype-- types of particles                                    [in]
!c     x-- coordinates of particles                              [in/out]
!c     vx-- velocities of particles                              [in/out]
!c     rho-- dnesities of particles                              [in/out]
!c     p-- pressure  of particles                                [in/out]
!c     u-- internal energy of particles                          [in/out]
!c     hsml-- smoothing lengths of particles                     [in/out]
!c     c-- sound velocity of particles                              [out]
!c     s-- entropy of particles                                     [out]
!c     e-- total energy of particles                                [out]
    implicit none
      include 'param.inc'

      integer ntotal, itype(maxn), maxtimestep, d, m, i, yesorno,&
      di,bi,stype(maxn),dtype(maxn)
      double precision x(dim,maxn), vx(dim, maxn), mass(maxn),rho(maxn),&
     &     p(maxn), u(maxn), c(maxn), s(maxn), e(maxn), hsml(maxn), dt,&
     dwdx(dim,max_interaction),ntotal1(maxn),ntotal2(maxn),ntotal3(maxn)

      double precision s1, s2,EE(maxn),miu(maxn), hxx(maxn),hyy(maxn),hxy(maxn),&
      gxx(maxn),gyy(maxn),coh(maxn),fai(maxn),KL(maxn),cohcoh,faifai,wd(maxn),st(maxn)

!2e-3 1000*0.001

!      do di=1,4
!        do bi=1,1
!
!        faifai=45.+(di-1.)*5.
!        cohcoh= 40.+(bi-1.)*10.

        call input(x, vx, mass, rho, p, u, itype, hsml, ntotal,ntotal1,&
        ntotal2,ntotal3,EE,miu,&
        coh,fai,KL,faifai,cohcoh,wd,st,stype,dtype)
        dt=1e-6!!!!!!!!s/step
!        write(*,*)'  *************************************************'
!        write(*,*)'          Please input the maximal time steps '
!        write(*,*)'  *************************************************'
!do i = 1, ntotal
!write(*,*)itype(i)
!enddo
        maxtimestep=1000000
        call time_integration(x,vx, mass, rho, p, u, c, s, e, itype, &
        hsml,ntotal, ntotal1,ntotal2,ntotal3, maxtimestep, dt ,&
        EE,miu,gxx,gyy,coh,fai,kL,wd,st,stype,dtype)
!        enddo
!      enddo

!     call time_print
!     call time_elapsed(s1)

!      call output(x, vx, mass, rho, p, u, c, itype, hsml, ntotal)
!      call time_print
!      call time_elapsed(s2)
!      write (*,*)'      Elapsed CPU time = ', s2-s1, ' s'


        write(*,*)'  **************************************************'
        write(*,*)'          Run more time steps ? (0=No, 1=yes) '
        write(*,*)'  **************************************************'
        read (*,*) yesorno
!        if (yesorno.ne.0) go to 1

      end
