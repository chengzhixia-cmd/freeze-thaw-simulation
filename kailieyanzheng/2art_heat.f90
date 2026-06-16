subroutine art_heat(ntotal, hsml, mass, x, vx, niac, rho, u, c, pair_i, pair_j, w, dwdx, dedt, wd, dwddt)
!----------------------------------------------------------------------
!     Enhanced Artificial Heat Conduction for Freeze-Thaw Slopes
implicit none
include "param.inc"

! 参数声明
integer, intent(in) :: ntotal, niac
integer, intent(in) :: pair_i(max_interaction), pair_j(max_interaction)
double precision, intent(in) :: hsml(maxn), mass(maxn), x(dim, maxn), vx(dim, maxn)
double precision, intent(in) :: rho(maxn), u(maxn), c(maxn), w(max_interaction)
double precision, intent(in) :: dwdx(dim, max_interaction), wd(maxn)
double precision, intent(out) :: dedt(maxn), dwddt(maxn)

integer :: i, j, k, d
double precision :: dx, dvx(dim), rr, h, mrho, mhsml, hvcc, mui, muj, muij, &
                    rdwdx, g1, g2, beta, gamma, epsilon_val, u_ij, u_avg, &
                    temp_diff, kappa, h_smooth, grad_wd_mag_i, grad_wd_mag_j, cv, &
                    distance_ratio, displacement_factor, min_dist, r, phase_factor
double precision, allocatable :: vcc(:), grad_wd_store(:,:), disp_history(:,:)

!--- 增强型人工热传导参数 ---
g1 = 0.25d0     ! 增加线性项系数 (原0.2)
g2 = 1.8d0      ! 增加二次项系数 (原1.5)
beta = 0.4d0    ! 温度梯度因子 (原0.3)
gamma = 0.15d0  ! 双曲正切缩放因子 (原0.1)
epsilon_val = 1d-8 ! 防止除零
cv = 1600.0d0   ! 单位 J/(kg·K)

! 分配动态数组
allocate(vcc(maxn), grad_wd_store(dim, maxn), disp_history(dim, maxn))

! 初始化数组
do i = 1, ntotal
    vcc(i) = 0.d0
    dedt(i) = 0.d0
    dwddt(i) = 0.d0
    do d = 1, dim
        grad_wd_store(d, i) = 0.d0
        disp_history(d, i) = 0.d0
    end do
end do

! 计算速度散度vcc
do k = 1, niac
    i = pair_i(k)
    j = pair_j(k)
    do d = 1, dim
        dvx(d) = vx(d, j) - vx(d, i)
    end do

    ! 使用点积计算
    hvcc = 0.d0
    do d = 1, dim
        hvcc = hvcc + dvx(d) * dwdx(d, k)
    end do

    vcc(i) = vcc(i) + mass(j) * hvcc / rho(j)
    vcc(j) = vcc(j) + mass(i) * hvcc / rho(i)
end do

! 计算温度梯度 (使用温度wd而不是内能u)
do k = 1, niac
    i = pair_i(k)
    j = pair_j(k)
    do d = 1, dim
        grad_wd_store(d, i) = grad_wd_store(d, i) + mass(j) * (wd(j) - wd(i)) * dwdx(d, k) / rho(j)
        grad_wd_store(d, j) = grad_wd_store(d, j) + mass(i) * (wd(i) - wd(j)) * dwdx(d, k) / rho(i)
    end do
end do

! 主计算循环
do k = 1, niac
    i = pair_i(k)
    j = pair_j(k)

    ! 计算中间量
    mhsml = (hsml(i) + hsml(j)) * 0.5d0
    mrho = (rho(i) + rho(j)) * 0.5d0
    rr = 0.d0
    rdwdx = 0.d0

    ! 计算粒子间距离和相对位移
    min_dist = 0.0d0
    do d = 1, dim
        dx = x(d, i) - x(d, j)
        rr = rr + dx * dx
        rdwdx = rdwdx + dx * dwdx(d, k)
        min_dist = min_dist + (disp_history(d, i) - disp_history(d, j))**2
    end do
    r = sqrt(rr)
    min_dist = sqrt(min_dist) + epsilon_val

    ! 距离比例因子 (处理过近粒子)
    distance_ratio = min(1.0d0, max(0.1d0, r / (0.3d0 * mhsml)))

    ! 位移因子 (检测粒子畸变)
    displacement_factor = 1.0d0 + 2.0d0 * exp(-0.5d0 * min_dist / mhsml)

    ! 计算温度梯度模量
    grad_wd_mag_i = 0.d0
    do d = 1, dim
        grad_wd_mag_i = grad_wd_mag_i + grad_wd_store(d, i)**2
    end do
    grad_wd_mag_i = sqrt(grad_wd_mag_i) + epsilon_val

    grad_wd_mag_j = 0.d0
    do d = 1, dim
        grad_wd_mag_j = grad_wd_mag_j + grad_wd_store(d, j)**2
    end do
    grad_wd_mag_j = sqrt(grad_wd_mag_j) + epsilon_val

    ! 相变增强因子 (冻融区特殊处理)
    phase_factor = 1.0d0
    if ((wd(i) > -2.0d0 .and. wd(i) < 2.0d0) .or. (wd(j) > -2.0d0 .and. wd(j) < 2.0d0)) then
        phase_factor = 2.0d0  ! 在相变温度附近增强扩散
    endif

    ! 增强型扩散系数 (添加位移因子)
    mui = phase_factor * (g1 * hsml(i) * c(i) * distance_ratio + &
          g2 * hsml(i)**2 * (abs(vcc(i)) - vcc(i)) + &
          beta * hsml(i)**2 * grad_wd_mag_i) * displacement_factor

    muj = phase_factor * (g1 * hsml(j) * c(j) * distance_ratio + &
          g2 * hsml(j)**2 * (abs(vcc(j)) - vcc(j)) + &
          beta * hsml(j)**2 * grad_wd_mag_j) * displacement_factor

    ! 双曲正切平滑函数
    u_ij = u(i) - u(j)
    u_avg = 0.5d0 * (abs(u(i)) + abs(u(j))) + epsilon_val
    h_smooth = tanh(gamma * abs(u_ij) / u_avg)

    ! 组合扩散系数
    muij = 0.5d0 * (mui + muj) * (1.d0 + h_smooth)

    ! 改进分母计算 (避免过小距离)
    rr = max(rr, (0.02d0 * mhsml)**2)  ! 增加保护距离
    h = muij / (mrho * rr) * rdwdx

    ! 计算能量导数
    dedt(i) = dedt(i) + mass(j) * h * (u(i) - u(j)) * distance_ratio
    dedt(j) = dedt(j) + mass(i) * h * (u(j) - u(i)) * distance_ratio

    ! 温度平滑项 (增强对畸变粒子的处理)
    temp_diff = wd(i) - wd(j)
    kappa = 0.15d0 * muij  ! 增大热扩散系数 (原0.1)

    ! 温度导数计算 (添加位移因子)
    dwddt(i) = dwddt(i) + displacement_factor * kappa * mass(j) / rho(j) * temp_diff * w(k) / hsml(i)**2
    dwddt(j) = dwddt(j) + displacement_factor * kappa * mass(i) / rho(i) * temp_diff * w(k) / hsml(j)**2

    ! 更新位移历史 (用于检测畸变)
    do d = 1, dim
        disp_history(d, i) = disp_history(d, i) + vx(d, i) * 0.1d0  ! 累积位移
        disp_history(d, j) = disp_history(d, j) + vx(d, j) * 0.1d0
    end do
end do

! 对称性修正和能量转换
do i = 1, ntotal
    dedt(i) = 2.0d0 * dedt(i)
    dwddt(i) = 2.0d0 * dwddt(i)

    ! 能量到温度的转换 (考虑相变潜热)
    if (wd(i) > -1.0d0 .and. wd(i) < 1.0d0) then
        ! 相变区使用等效热容
        dwddt(i) = dwddt(i) + dedt(i) / (mass(i) * (cv + 300000.0d0 / 2.0d0))
    else
        dwddt(i) = dwddt(i) + dedt(i) / (mass(i) * cv)
    end if

    ! 重置位移历史 (每100步)
!    if (mod(itimestep, 100) == 0) then
!        do d = 1, dim
!            disp_history(d, i) = 0.d0
!        end do
!    end if
end do

! 释放内存
deallocate(vcc, grad_wd_store, disp_history)
end subroutine art_heat
!subroutine art_heat(ntotal, hsml, mass, x, vx, niac, rho, u, c, pair_i, pair_j, w, dwdx, dedt, wd, dwddt)
!!----------------------------------------------------------------------
!!     Enhanced Artificial Heat Conduction with Temperature Smoothing
!implicit none
!include "param.inc"
!
!! 参数声明修正
!integer, intent(in) :: ntotal, niac
!integer, intent(in) :: pair_i(max_interaction), pair_j(max_interaction)
!double precision, intent(in) :: hsml(maxn), mass(maxn), x(dim, maxn), vx(dim, maxn)
!double precision, intent(in) :: rho(maxn), u(maxn), c(maxn), w(max_interaction)
!double precision, intent(in) :: dwdx(dim, max_interaction), wd(maxn)
!double precision, intent(out) :: dedt(maxn), dwddt(maxn)
!
!integer :: i, j, k, d
!double precision :: dx, dvx(dim), rr, h, mrho, mhsml, hvcc, mui, muj, muij, &
!                    rdwdx, g1, g2, beta, gamma, epsilon, u_ij, u_avg, &
!                    temp_diff, kappa, h_smooth, grad_u_mag_i, grad_u_mag_j, cv
!double precision, allocatable :: vcc(:), grad_u_store(:,:)
!
!!--- 增强型人工热传导参数 ---
!g1 = 0.2d0    ! 增加线性项系数
!g2 = 1.5d0    ! 增加二次项系数
!beta = 0.3d0  ! 温度梯度因子
!gamma = 0.1d0 ! 双曲正切缩放因子
!epsilon = 1d-8 ! 防止除零
!cv = 1600.0d0  ! 单位 J/(kg·K)
!
!! 分配动态数组
!allocate(vcc(maxn), grad_u_store(dim, maxn))
!
!! 初始化数组
!do i = 1, ntotal
!    vcc(i) = 0.d0
!    dedt(i) = 0.d0
!    dwddt(i) = 0.d0
!    do d = 1, dim
!        grad_u_store(d, i) = 0.d0
!    end do
!end do
!
!! 计算速度散度vcc
!do k = 1, niac
!    i = pair_i(k)
!    j = pair_j(k)
!    do d = 1, dim
!        dvx(d) = vx(d, j) - vx(d, i)
!    end do
!
!    ! 使用点积计算
!    hvcc = 0.d0
!    do d = 1, dim
!        hvcc = hvcc + dvx(d) * dwdx(d, k)
!    end do
!
!    vcc(i) = vcc(i) + mass(j) * hvcc / rho(j)
!    vcc(j) = vcc(j) + mass(i) * hvcc / rho(i)
!end do
!
!! 计算内能梯度
!do k = 1, niac
!    i = pair_i(k)
!    j = pair_j(k)
!    do d = 1, dim
!        grad_u_store(d, i) = grad_u_store(d, i) + mass(j) * (u(j) - u(i)) * dwdx(d, k) / rho(j)
!        grad_u_store(d, j) = grad_u_store(d, j) + mass(i) * (u(i) - u(j)) * dwdx(d, k) / rho(i)
!    end do
!end do
!
!! 主计算循环
!do k = 1, niac
!    i = pair_i(k)
!    j = pair_j(k)
!
!    ! 计算中间量
!    mhsml = (hsml(i) + hsml(j)) * 0.5d0
!    mrho = (rho(i) + rho(j)) * 0.5d0
!    rr = 0.d0
!    rdwdx = 0.d0
!
!    do d = 1, dim
!        dx = x(d, i) - x(d, j)
!        rr = max(rr, (0.01 * mhsml)**2)  ! 防止rr接近零
!        rdwdx = rdwdx + dx * dwdx(d, k)
!    end do
!
!    ! 修复梯度模量计算 - 括号匹配
!    grad_u_mag_i = 0.d0
!    do d = 1, dim
!        grad_u_mag_i = grad_u_mag_i + grad_u_store(d, i)**2
!    end do
!    grad_u_mag_i = sqrt(grad_u_mag_i) + epsilon
!
!    grad_u_mag_j = 0.d0
!    do d = 1, dim
!        grad_u_mag_j = grad_u_mag_j + grad_u_store(d, j)**2
!    end do
!    grad_u_mag_j = sqrt(grad_u_mag_j) + epsilon
!
!    ! 增强型扩散系数
!    mui = g1 * hsml(i) * c(i) + g2 * hsml(i)**2 * (abs(vcc(i)) - vcc(i)) + beta * hsml(i)**2 * grad_u_mag_i
!    muj = g1 * hsml(j) * c(j) + g2 * hsml(j)**2 * (abs(vcc(j)) - vcc(j)) + beta * hsml(j)**2 * grad_u_mag_j
!
!    ! 双曲正切平滑函数
!    u_ij = u(i) - u(j)
!    u_avg = 0.5d0 * (abs(u(i)) + abs(u(j))) + epsilon
!    h_smooth = tanh(gamma * abs(u_ij) / u_avg)
!
!    ! 组合扩散系数
!    muij = 0.5d0 * (mui + muj) * (1.d0 + h_smooth)
!
!    ! 改进分母计算
!    h = muij / (mrho * rr) * rdwdx
!
!    ! 计算能量导数
!    dedt(i) = dedt(i) + mass(j) * h * (u(i) - u(j))
!    dedt(j) = dedt(j) + mass(i) * h * (u(j) - u(i))
!
!    ! 温度平滑项
!    temp_diff = wd(i) - wd(j)
!    kappa = 0.1d0 * muij  ! 热扩散系数
!
!    ! 温度导数计算
!    dwddt(i) = dwddt(i) + kappa * mass(j) / rho(j) * temp_diff * w(k) / hsml(i)**2
!    dwddt(j) = dwddt(j) + kappa * mass(i) / rho(i) * temp_diff * w(k) / hsml(j)**2
!end do
!
!! 对称性修正和能量转换
!do i = 1, ntotal
!    dedt(i) = 2.0d0 * dedt(i)
!    dwddt(i) = 2.0d0 * dwddt(i)
!
!    ! 能量到温度的转换
!    dwddt(i) = dwddt(i) + dedt(i) / (mass(i) * cv)
!end do
!
!! 释放内存
!deallocate(vcc, grad_u_store)
!end subroutine
!subroutine art_heat(ntotal,hsml,mass,x,vx,niac,rho,u,c,pair_i,pair_j,w,dwdx,dedt)
!!----------------------------------------------------------------------
!!     Subroutine to calculate the artificial heat(Fulk, 1994, p, a-17)
!
!!     ntotal : Number of particles                                  [in]
!!     hsml   : Smoothing Length                                     [in]
!!     mass   : Particle masses                                      [in]
!!     x      : Coordinates of all particles                         [in]
!!     vx     : Velocities of all particles                          [in]
!!     rho    : Density                                              [in]
!!     u      : specific internal energy                             [in]
!!     c      : Sound veolcity                                       [in]
!!     niac   : Number of interaction pairs                          [in]
!!     pair_i : List of first partner of interaction pair            [in]
!!     pair_j : List of second partner of interaction pair           [in]
!!     w      : Kernel for all interaction pairs                     [in]
!!     dwdx   : Derivative of kernel with respect to x, y and z      [in]
!!     dedt   : produced artificial heat, adding to energy Eq.      [out]
!implicit none
!include  "param.inc"
!integer ntotal(max_interaction),niac(max_interaction),&
!pair_i(max_interaction),pair_j(max_interaction)
!doubleprecision hsml(maxn),mass(maxn),x(dim,maxn),vx(dim,maxn),rho(maxn),u(maxn),&
!c(maxn),w(max_interaction),dwdx(dim,max_interaction),dedt(maxn)
!
!integer i,j,k,d
!double precision dx,dvx(dim),vr,rr,h,mc,mrho,mhsml,vcc(maxn),hvcc,mui,muj,muij,&
!rdwdx,g1,g2
!!---  Parameter for the artificial heat conduction:
!g1=0.1
!g2=1.0
!
!do i=1,ntotal(max_interaction)
!    vcc(i)=0.e0
!    dedt(i)=0.e0
!enddo
!
!do k=1,niac(max_interaction)
!    i=pair_i(k)
!    j=pair_j(k)
!    do d=1,dim
!        dvx(d)=vx(d,j)-vx(d,i)
!    enddo
!   hvcc=dvx(1)*dwdx(1,k)
!    do d=2,dim
!        hvcc=hvcc+dvx(d)*dwdx(d,k)
!    enddo
!    vcc(i)=vcc(i)+mass(j)*hvcc/rho(j)
!    vcc(j)=vcc(j)+mass(i)*hvcc/rho(i)
!enddo
!do k=1,niac(max_interaction)
!    i=pair_i(k)
!    j=pair_j(k)
!    mhsml=(hsml(i)+hsml(j))/2
!    mrho=0.5e0*(rho(i)+rho(j))
!    rr=0.e0
!    rdwdx=0.e0
!      do d=1,dim
!        dx=x(d,i)-x(d,j)
!        rr=rr+dx*dx
!        rdwdx=rdwdx+dx*dwdx(d,k)
!      enddo
!    mui=g1*hsml(i)*c(i)+g2*hsml(i)**2*(abs(vcc(i))-vcc(i))
!    muj=g1*hsml(j)*c(j)+g2*hsml(j)**2*(abs(vcc(j))-vcc(j))
!    muij=0.5*(mui+muj)
!    h=muij/(mrho*(rr+0.01*mhsml**2))*rdwdx
!    dedt(i)=dedt(i)+mass(j)*h*(u(i)-u(j))
!    dedt(j)=dedt(j)+mass(i)*h*(u(j)-u(i))
!enddo
!do i=1,ntotal(max_interaction)
!dedt(i)=2.0e0*dedt(i)
!enddo
!end subroutine
