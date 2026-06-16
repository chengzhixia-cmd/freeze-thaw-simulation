
!---------------------------------------------------------
!     Including file for parameters and constants used
!     in the entire SPH software packages.
!---------------------------------------------------------

!     dim : Dimension of the problem (1, 2 or 3)
!     r_dim : Real Dimension of the problem (1, 2 or 3)
      integer , parameter:: dim= 2
      integer , parameter:: r_dim= 2


!     maxn    : Maximum number of particles
!     max_interation : Maximum number of interaction pairs
      integer maxn,max_interaction
      parameter ( maxn    = 70000 ,&
     &            max_interaction = 20* maxn )

     ! ===== monitor flags & accumulators =====
      integer          house_flag
      double precision contact_acc
      double precision contact_ax(dim, maxn)
      common /house_mon/ house_flag(maxn), contact_acc(dim, maxn)
      ! 房屋追踪相关变量
      integer house_particles(maxn), n_house_total
      logical house_initialized
      common /house_tracking/ house_particles, n_house_total, house_initialized

!     Parameters for the computational geometry,
!     x_maxgeom : Upper limit of allowed x-regime
!     x_mingeom : Lower limit of allowed x-regime
!     y_maxgeom : Upper limit of allowed y-regime
!     y_mingeom : Lower limit of allowed y-regime
!     z_maxgeom : Upper limit of allowed z-regime
!     z_mingeom : Lower limit of allowed z-regime
      double precision x_maxgeom,x_mingeom,y_maxgeom,&
     &                 y_mingeom,z_maxgeom,z_mingeom
      parameter ( x_maxgeom =  150.,&
     &            x_mingeom = -0.5   ,&
     &            y_maxgeom =  45 ,&
     &            y_mingeom = -0.5   ,&
     &            z_maxgeom =  0     ,&
     &            z_mingeom = 0    )

!     SPH algorithm for particle approximation (pa_sph)
!     pa_sph = 1 : (e.g. (p(i)+p(j))/(rho(i)*rho(j))
!              2 : (e.g. (p(i)/rho(i)**2+p(j)/rho(j)**2)
      integer pa_sph
      parameter(pa_sph = 2)

!     Nearest neighbor particle searching (nnps) method
!     nnps = 1 : Simplest and direct searching
!            2 : Sorting grid linked list
!            3 : Tree algorithm
      integer nnps
      parameter(nnps = 2 )

!     Smoothing length evolution (sle) algorithm
!     sle = 0 : Keep unchanged
!           1 : h = fac * (m/rho)^(1/dim)
!           2 : dh/dt = (-1/dim)*(h/rho)*(drho/dt)
!           3 : Other approaches (e.g. h = h_0 * (rho_0/rho)**(1/dim) )

      integer sle
      parameter(sle = 0)

!     Smoothing kernel function
!     skf = 1, cubic spline kernel by W4 - Spline (Monaghan 1985)
!         = 2, Gauss kernel   (Gingold and Monaghan 1981)
!         = 3, Quintic kernel (Morris 1997)
      integer skf
      parameter(skf = 1)

!     Switches for different senarios

!     summation_density = .TRUE. : Use density summation model in the code,
!                        .FALSE.: Use continuiity equation
!     average_velocity = .TRUE. : Monaghan treatment on average velocity,
!                       .FALSE.: No average treatment.
!     config_input = .TRUE. : Load initial configuration data,
!                   .FALSE.: Generate initial configuration.
!     virtual_part = .TRUE. : Use virtual particle,
!                   .FALSE.: No use of virtual particle.
!     vp_input = .TRUE. : Load virtual particle information,
!               .FALSE.: Generate virtual particle information.
!     visc = .true. : Consider viscosity,
!           .false.: No viscosity.
!     ex_force =.true. : Consider external force,
!               .false.: No external force.
!     visc_artificial = .true. : Consider artificial viscosity,
!                      .false.: No considering of artificial viscosity.
!     heat_artificial = .true. : Consider artificial heating,
!                      .false.: No considering of artificial heating.
!     self_gravity = .true. : Considering self_gravity,
!                    .false.: No considering of self_gravity
!     nor_density =  .true. : Density normalization by using CSPM,
!                    .false.: No normalization.
      logical summation_density, average_velocity, config_input,&
     &        virtual_part, vp_input, visc, ex_force, heat_artificial,&
     &        visc_artificial, self_gravity, nor_density
      parameter ( summation_density  = .false. )
      parameter ( average_velocity  = .true. )
      parameter ( config_input  = .true. )
      parameter ( virtual_part  = .false. )
      parameter ( vp_input  = .false.  )
      parameter ( visc  = .true.  )
      parameter ( ex_force  = .true.)
      parameter ( visc_artificial  = .true. )
      parameter ( heat_artificial  = .false. )
      parameter ( self_gravity  = .true. )
      parameter ( nor_density  = .true. )

!     Symmetry of the problem
!     nsym = 0 : no symmetry,
!          = 1 : axis symmetry,
!          = 2 : center symmetry.
      integer    nsym
      parameter ( nsym = 0)

!     Control parameters for output
!     movie: Write simulation data every time step.
!     int_stat = .true. : Print statistics about SPH particle interactions.
!                        including virtual particle information.
!     print_step: Print Timestep (On Screen)
!     save_step : Save Timestep    (To Disk File)
!     moni_particle: The particle number for information monitoring.
      logical movie
      parameter ( movie = .true. )
      logical int_stat
      parameter ( int_stat = .false. )
      integer print_step, save_step, moni_particle
      parameter ( print_step =1000,&
     &            save_step =1000,&
     &            moni_particle =1500)

      double precision pi
      parameter (pi = 3.14159265358979323846)

!     Simulation cases
!     shocktube = .true. : carry out shock tube simulation
!     shearcavity = .true. : carry out shear cavity simulation
      logical shocktube, shearcavity
      parameter ( shocktube  = .false.)
      parameter ( shearcavity  = .true. )
!     method cases
!     xia = .true. : mix
!     zhou = .true. : knnel broken
!     shu = .true. : stress drop
      logical xia, zhou ,shu
      parameter ( xia = .false.)
      parameter ( zhou  = .true.)
      parameter ( shu  = .false. )
