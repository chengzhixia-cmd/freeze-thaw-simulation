      subroutine single_step(itimestep, dt, ntotal,ntotal1,ntotal2,ntotal3,hsml, mass, x, vx,&
     &           u, s,rho, p, t, tdsdt, dx, dvx, du, ds, drho,itype, av,&
     &           sigxx, sigyy, sigzz, sigxy, sigxz, sigyz, txx, tyy, &
     &           tzz, txy, txz, tyz, detxx, detxy, detxz, detyy, detyz,&
     &           detzz,coh,fai,sig1,sig3,sig,tao,EE,miu,gxx,gyy,gxy,KL,&
                 ax,wd,dwddt,st,dhdt,ks,stype,damage_index,dtype,av_wd)


!c----------------------------------------------------------------------
!c   Subroutine to determine the right hand side of a differential
!c   equation in a single step for performing time integration
!
!c   In this routine and its subroutines the SPH algorithms are performed.
!c     itimestep: Current timestep number                            [in]
!c     dt       : Timestep                                           [in]
!c     ntotal   :  Number of particles                               [in]
!c     hsml     :  Smoothing Length                                  [in]
!c     mass     :  Particle masses                                   [in]
!c     x        :  Particle position                                 [in]
!c     vx       :  Particle velocity                                 [in]
!c     u        :  Particle internal energy                          [in]
!c     s        :  Particle entropy (not used here)                  [in]
!c     rho      :  Density                                       [in/out]
!c     p        :  Pressure                                         [out]
!c     t        :  Temperature                                   [in/out]
!c     tdsdt    :  Production of viscous entropy t*ds/dt            [out]
!c     dx       :  dx = vx = dx/dt                                  [out]
!c     dvx      :  dvx = dvx/dt, force per unit mass                [out]
!c     du       :  du  = du/dt                                      [out]
!c     ds       :  ds  = ds/dt                                      [out]
!c     drho     :  drho =  drho/dt                                  [out]
!c     itype    :  Type of particle                                 [in]
!c     av       :  Monaghan average velocity                        [out]
!c      EE-- elstic module                                        [input]
!c      miu--boso ratio                                           [input]

      implicit none
      include 'param.inc'

      integer itimestep,ntotal1,ntotal2,ntotal3,ntotal, itype(maxn),dtype(maxn)
      double precision dt, hsml(maxn), mass(maxn), x(dim,maxn),&
     &       vx(dim,maxn), u(maxn), s(maxn), rho(maxn), p(maxn), &
     &       t(maxn), tdsdt(maxn), dx(dim,maxn), dvx(dim,maxn), &
     &       du(maxn), ds(maxn), drho(maxn), av(dim, maxn)
      integer i, d, nvirt, niac, pair_i(max_interaction),&
     &        pair_j(max_interaction), ns(maxn),stype(maxn)
      double precision w(max_interaction), dwdx(dim,max_interaction),  &
     &       indvxdt(dim,maxn),exdvxdt(dim,maxn),ardvxdt(dim,maxn), &
     &       avdudt(maxn), ahdudt(maxn), c(maxn), eta(maxn),sigxx(maxn), sigyy(maxn), sigzz(maxn),&
     &   sigxy(maxn), sigxz(maxn), sigyz(maxn),hxx(maxn),hyy(maxn),hxy(maxn)
     double precision  txx(maxn),tyy(maxn),txy(maxn),tzz(maxn),tyz(maxn),txz(maxn),&
              detxx(maxn),detyy(maxn),detxy(maxn),detzz(maxn),detyz(maxn),detxz(maxn),&
              G,EE(maxn),miu(maxn),coh(maxn),fai(maxn),sig1(maxn),sig3(maxn),sig(maxn),&
              tao(maxn),yield(maxn),gxx(maxn),gyy(maxn),gxy(maxn),KL(maxn),ax(dim,maxn),&
              wd(maxn),dwddt(maxn),qx(dim,maxn),ks(dim,maxn),bdwdx(dim,max_interaction),&
              dhdt(maxn),st(maxn),damage_index(maxn), av_wd(maxn)
      do  i=1,ntotal
        avdudt(i) = 0.
        ahdudt(i) = 0.
        do  d=1,dim
          indvxdt(d,i) = 0.
          ardvxdt(d,i) = 0.
          exdvxdt(d,i) = 0.
        enddo
      enddo

!c---  Positions of virtual (boundary) particles:

      nvirt = 0
      if (virtual_part) then
        call virt_part(itimestep, ntotal,nvirt,hsml,mass,x,vx,&
     &       rho,u,p,itype,dt)
      endif

!c---  Interaction parameters, calculating neighboring particles
!c     and optimzing smoothing length

      if (nnps.eq.1) then
        call direct_find(itimestep, ntotal+nvirt,hsml,x,niac,pair_i,&
     &       pair_j,w,dwdx,ns)
      else if (nnps.eq.2) then
        call link_list(itimestep, ntotal+nvirt,hsml(1),x,niac,pair_i,&
     &       pair_j,w,dwdx,ns,sig1,sig3,tao,sig,yield,itype,miu,coh,fai,&
             KL,bdwdx,damage_index)
      else if (nnps.eq.3) then
        call tree_search(itimestep, ntotal+nvirt,hsml,x,niac,pair_i,&
     &       pair_j,w,dwdx,ns)
      endif
!c---  Density approximation or change rate

      if (summation_density) then
        call sum_density(ntotal+nvirt,hsml,mass,niac,pair_i,pair_j,w,&
     &       itype,rho)
      else
        call con_density(ntotal+nvirt,mass,niac,pair_i,pair_j,&
     &       dwdx,vx, itype,x,rho, drho)
      endif

!!c---  Dynamic viscosity:
!
!      if (visc) call viscosity(ntotal,itype,x,rho,eta,G,miu)

!c---  Internal forces:
      call int_force(itimestep,dt,ntotal,ntotal1,ntotal2,ntotal3,hsml,mass,vx,niac,rho,&
     &        eta,pair_i,pair_j,dwdx,u,itype,x,t,c,p,indvxdt,tdsdt,du,&
     &        sigxx, sigyy, sigzz, sigxy, sigxz, sigyz, txx, tyy, tzz,&
     &        txy, txz, tyz, detxx, detxy, detxz, detyy, detyz, detzz,coh,fai,&
          sig1,sig3,sig,tao,EE,miu,gxx,gyy,gxy,KL,wd,dwddt,st,dhdt,bdwdx,ks,stype)

!c---  Artificial viscosity:

      if (visc_artificial) call art_visc(ntotal+nvirt,hsml,&
     &      mass,x,vx,niac,rho,c,pair_i,pair_j,w,dwdx,ardvxdt,avdudt,EE)

!c---  External forces:

      if (ex_force) call ext_force(ntotal+nvirt,mass,x,niac,&
     &                   pair_i,pair_j,itype, hsml, exdvxdt)


!c     Calculating the neighboring particles and undating HSML

      if (sle.ne.0) call h_upgrade(dt,ntotal, mass, vx, rho, niac, &
     &                   pair_i, pair_j, dwdx, hsml)

      if (heat_artificial) call art_heat(ntotal,hsml,&
     &         mass,x,vx,niac,rho,u,c,pair_i,pair_j,w,dwdx,ahdudt,wd, dwddt)

!c     Calculating average velocity of each partile for avoiding penetration

      if (average_velocity) call av_vel(ntotal,mass,niac,pair_i,&
     &                           pair_j, w, vx, rho, av,wd, av_wd,itype)

!c---  Convert velocity, force, and energy to f and dfdt

      do i=1,ntotal
        if(dtype(i)==2)then
            dvx(1,i) = indvxdt(1,i)+ exdvxdt(1,i) + ardvxdt(1,i)
            dvx(2,i) = 0!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!固定Y方向位移
        else if(dtype(i)==3)then
            dvx(1,i) = indvxdt(1,i)+ exdvxdt(1,i) + ardvxdt(1,i)
            dvx(2,i) = 0!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!固定Y方向位移
        else
            do d=1,dim
              dvx(d,i) = indvxdt(d,i)+ exdvxdt(d,i) + ardvxdt(d,i)
            enddo
        end if
        enddo
      if (mod(itimestep,print_step).eq.0) then
          write(*,*)
          write(*,*) '**** Information for particle ****', &
     &        		moni_particle
          write(*,101)'internal ax ','internal ay','itype ',&
     &         		'yield','total ax ','total ay ',"sig1","sig3","sigyy","sigxx","st","wd"
          write(*,100)indvxdt(1,moni_particle),indvxdt(2,moni_particle),itype(moni_particle)+1.,&
     &                yield(moni_particle),dvx(1,moni_particle),dvx(2,moni_particle),&
                      sig1(moni_particle),sig3(moni_particle),sigyy(moni_particle),sigxx(moni_particle),&
                      st(moni_particle),wd(moni_particle)
      endif
101   format(1x,12(2x,a12))
100   format(1x,12(2x,e12.6))

      end



