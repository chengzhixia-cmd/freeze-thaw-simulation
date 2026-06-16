subroutine input(x, vx, mass, rho, p, u, itype, hsml, ntotal, ntotal1, &
                ntotal2, ntotal3, EE, miu, coh, fai, KL, faifai, cohcoh, wd, st, stype, dtype)
! 非均质岩边坡模型
!----------------------------------------------------------------------
!     Subroutine for loading or generating initial particle information
!
!     x-- coordinates of particles                                 [out]
!     vx-- velocities of particles                                 [out]
!     mass-- mass of particles                                     [out]
!     rho-- densities of particles                                 [out]
!     p-- pressure of particles                                    [out]
!     u-- internal energy of particles                             [out]
!     itype-- types of particles                                   [out]
!     hsml-- smoothing lengths of particles                        [out]
!     ntotal-- total particle number                               [out]
      implicit none
      include 'param.inc'
      integer itype(maxn), ntotal, ntotal1, ntotal2, ntotal3
      double precision x(dim, maxn), vx(dim, maxn), mass(maxn), &
                       p(maxn), u(maxn), hsml(maxn), rho(maxn), &
                       faifai, cohcoh
      double precision EE(maxn), miu(maxn), coh(maxn), fai(maxn), KL(maxn), &
                      wd(maxn), st(maxn), dx, SRF
      integer i, j, k, seed(33), dtype(maxn), stype(maxn), ii, k1,jx,jy
      real(8) xrr, rand_num
      ! ====== 房屋参数 ======
double precision :: house_x_start, house_width, house_height, roof_height
double precision :: pillar_width, shrink_ratio
double precision :: y_base_h, y_top_h, y_top_roof_h, span_h
double precision :: hx0, hx1, xl_h, xr_h, yrow_h, house_x_end
integer :: n_layer_h, col_h, jj_h, px_h
integer :: n_houses, n_cols, n_rows, row_id, col_id
double precision :: bay_width, row_gap, hx(0:10)   ! 预留足够下标
double precision :: beam_thk, current_y_base
integer :: ilo, ihi
double precision :: hx_beam(0:10), col_shift, hx_col(0:10)
! 斜腹杆 —— 用等分参数 t 精确对齐到底梁/顶梁
integer :: nstep
double precision :: t
integer :: ntotal_before_house, house_count
      ! 边坡几何参数
      double precision base_thickness, slope_height, base_length, top_length
      double precision slope_angle_rad, total_length
      double precision slope_start_x, slope_end_x, top_start_x, top_end_x
      double precision base_top_y, top_base_y
      integer n_layers_x, n_layers_y, n_base, n_bottom, n_slope, n_top
      double precision x_pos, y_pos, y_max
     double precision area_slope,  boundary_exclusion
real(8) :: a_slope, b_slope        ! 斜边直线方程参数 y = a_slope*x + b_slope
real(8) :: dist_to_slope           ! 点到斜边的距离
real(8) :: dist_start, dist_end    ! 节理起点和终点到斜边的距离
real(8) :: center_x, center_y, start_x, start_y, end_x, end_y, dist,slope_end_y, slope_start_y
integer :: slope_flag(maxn)  ! 0=基座, 1=斜坡, 2=坡顶
      ! 节理参数
      integer, parameter :: n_joint_sets = 1      ! 3组节理
            double precision joint_angles(n_joint_sets)
      double precision joint_min_length(n_joint_sets)
      double precision joint_max_length(n_joint_sets)
      double precision joint_density(n_joint_sets)
      double precision joint_thickness
      integer joint_particles(n_joint_sets)
    double precision grid_dx, grid_dy, threshold
    real(8) ::  C_slope, denom_slope
      integer grid_nx, grid_ny
      double precision  length, angle_rad, y_slope
!      double precision dist, threshold,y_slope
      logical in_joint
     integer n_joints
      joint_angles(n_joint_sets) = 30. ! 节理角度(度)
       joint_min_length(n_joint_sets) =3.! 最小长度(m)
       joint_max_length(n_joint_sets) =3. ! 最大长度(m)
      joint_density(n_joint_sets) =0.17! 条数/平方米
       joint_thickness = 0.15   ! 节理厚度(m)
      joint_particles(n_joint_sets) = 0
!c     Initialize model parameters
      base_thickness = 7.0      ! 基座厚度 3m
      slope_height = 36.0        ! 斜坡高度 10m (总高13m - 基座3m)
      base_length =70.0         ! 坡底长度 10m
      top_length = 30.0          ! 坡顶长度 12m
      slope_angle_rad =75./180.0*3.1415926  ! 26.57度坡度
      total_length = base_length + slope_height/tan(slope_angle_rad) + top_length  ! 总长度32m

      ! 关键位置坐标
      slope_start_x = base_length                     ! 斜坡起点x坐标 (10m)
      slope_end_x = slope_start_x + slope_height/tan(slope_angle_rad)  ! 斜坡终点x坐标 (20m)
      top_start_x = slope_end_x                       ! 坡顶起点x坐标 (20m)
      top_end_x = top_start_x + top_length            ! 坡顶终点x坐标 (32m)
      base_top_y = base_thickness                     ! 基座顶部y坐标 (3m)
      top_base_y = base_top_y + slope_height          ! 坡顶底部y坐标 (13m)

      ! 粒子间距
      dx = 0.2! 粒子间距15cm
!      threshold = dx * 0.6  ! 节理影响阈值

      SRF = 1.0
      ntotal = 0

      ! 设置随机种子
      do k = 1, 33
          seed = 3
      enddo
      call random_seed(put=seed)

      write(*,*) '  **************************************************'
      write(*,*) '      Generating particle configuration...'
      write(*,*) '  **************************************************'
      write(*,*) '  Total model length: ', total_length, ' m'
      write(*,*) '  Total model height: ', top_base_y, ' m'
      write(*,*) '  Particle spacing: ', dx, ' m'

! ====================== 1. 生成基座粒子 (整个底部区域) ======================
      write(*,*) '  Generating base particles...'
      n_base = 0
      do i = 1, nint(total_length/dx)
          do j = 1, nint(base_thickness/dx)
              x(1, ntotal+1) = (i-1)*dx
              x(2, ntotal+1) = (j-1)*dx
              ntotal = ntotal + 1
              n_base = n_base + 1
          enddo
      enddo
      write(*,*) '  Base particles generated: ', n_base
! ====================== 3. 生成斜坡填土粒子 ======================
      write(*,*) '  Generating slope particles...'
      n_slope = 0
      do i = nint(slope_start_x/dx)+1, nint(slope_end_x/dx)
          x_pos = (i-1)*dx
          ! 计算斜坡高度 (从基座顶部开始)
          y_max = base_top_y + (x_pos - slope_start_x)*tan(slope_angle_rad)

          ! 计算该x位置需要的粒子层数
          do j = nint(base_thickness/dx)+1, nint(y_max/dx)
              y_pos = (j-1)*dx
              ! 只生成斜坡线以下的粒子
              if (y_pos <= y_max) then
                  x(1, ntotal+1) = x_pos
                  x(2, ntotal+1) = y_pos
                  ntotal = ntotal + 1
                  n_slope = n_slope + 1
              ! 斜坡粒子标记为1
                slope_flag(ntotal) = 1
              endif
          enddo
      enddo
      write(*,*) '  Slope particles generated: ', n_slope

! ====================== 4. 生成坡顶水平填土粒子 ======================
      write(*,*) '  Generating top fill particles...'
      n_top = 0
      do i = nint(top_start_x/dx)+1, nint(top_end_x/dx)
          do j = nint(base_thickness/dx)+1, nint(top_base_y/dx)
              x(1, ntotal+1) = (i-1)*dx
              x(2, ntotal+1) = (j-1)*dx
              ntotal = ntotal + 1
              n_top = n_top + 1
            ! 坡顶粒子标记为2
              slope_flag(ntotal) = 2
          enddo
      enddo
      write(*,*) '  Top fill particles generated: ', n_top
      write(*,*) '  Total particles generated: ', ntotal
! ---- 新增：为已存在的粒子清零房屋标记 ----
      do i = 1, ntotal
        house_flag(i) = 0
      enddo

! ====================== 5. 生成房屋（6柱/5跨 × 3排；底两排仅保留底梁） ======================
ntotal_before_house = ntotal
house_x_start = 25.0d0            ! 起始 x
pillar_width  = 4.0d0*dx          ! 柱/梁/腹杆厚度 = 4 层粒子
n_layer_h     = 4                 ! 所有构件厚度层数 → 4 层
house_height  = 5.0d0             ! 柱高略降
roof_height   = 2.0d0             ! 梯形屋架高度
shrink_ratio  = 0.30d0            ! 顶梁内收比例（保持原逻辑）

n_houses  = 5           ! 5座房 → 5跨
n_cols    = n_houses    ! 需要 6 根柱
bay_width = 5.0d0       ! 加大柱间距
n_rows    = 3           ! 三排
row_gap   = 0.6d0       ! 排与排之间净距
beam_thk  = n_layer_h*dx

! 预计算每排 6 根柱的 x 位置
col_shift = 0.1d0*shrink_ratio*bay_width        ! 柱子的左移量（可调小）
do col_id = 0, n_cols
  hx_beam(col_id) = house_x_start + col_id*bay_width
  if (col_id == 0) then
     hx_col(col_id) = hx_beam(col_id)           ! 最左列不移动
  else
     hx_col(col_id) = hx_beam(col_id) - col_shift
  end if
enddo

! 逐排向上搭建；第2、3排柱子“坐”在下排底横梁上
current_y_base = base_top_y
do row_id = 0, n_rows-1

  y_base_h     = current_y_base
  y_top_h      = y_base_h + house_height
  y_top_roof_h = y_top_h + roof_height

  ! ---- 柱子：6 根 × 4 层厚 ----
  do col_h = 0, n_cols
    do px_h = 0, n_layer_h-1
      hx0 = hx_col(col_h) + px_h*dx
      do j = nint(y_base_h/dx)+1, nint(y_top_h/dx)
        ntotal      = ntotal + 1
        x(1,ntotal) = hx0
        x(2,ntotal) = (j-1)*dx
        house_flag(ntotal) = 1
      enddo
    enddo
  enddo

  ! ---- 每跨处理：第1、2排只建底横梁；第3排建完整梯形 ----
  do col_h = 0, n_cols-1
    hx0   = hx_beam(col_h)
    hx1   = hx_beam(col_h+1)
    span_h = hx1 - hx0

    ! 底横梁（所有排都有；供上排柱子“落在梁上”）
    do jj_h = 0, n_layer_h-1
      yrow_h = y_top_h + jj_h*dx
      ilo = int(floor(hx0/dx))
      ihi = int(ceiling((hx1 + (n_layer_h-1)*dx)/dx))
    do i = ilo, ihi
        ntotal      = ntotal + 1
        x(1,ntotal) = i*dx
        x(2,ntotal) = yrow_h
        house_flag(ntotal) = 1
      enddo
    enddo

    if (row_id == 2) then
      ! ------ 仅第三排：顶横梁 + 左右斜腹杆 ------
      xl_h = hx0 + shrink_ratio*span_h
      xr_h = hx1 - shrink_ratio*span_h
      ! 顶横梁
      do jj_h = 0, n_layer_h-1
        yrow_h = y_top_roof_h + jj_h*dx
        do i = nint(xl_h/dx), nint(xr_h/dx)
          ntotal      = ntotal + 1
          x(1,ntotal) = i*dx
          x(2,ntotal) = yrow_h
          house_flag(ntotal) = 1
        enddo
      enddo
      ! 斜腹杆
        nstep = max(1, nint((y_top_roof_h - y_top_h)/dx))  ! 步数（至少 1）
     do j = 0, nstep
        t = dble(j)/dble(nstep)                 ! t∈[0,1]，保证最后一步恰为 1
        yrow_h = y_top_h + t*(y_top_roof_h - y_top_h)

      ! 左斜腹杆：从柱线内收到顶梁左端
        xl_h = hx0 + (shrink_ratio*span_h)*t
     do px_h = 0, n_layer_h-1
        ntotal      = ntotal + 1
        x(1,ntotal) = xl_h + px_h*dx
       x(2,ntotal) = yrow_h
       house_flag(ntotal) = 1
    enddo

      ! 右斜腹杆：从右柱外侧向内收至顶梁右端（保证最上端与顶梁对齐）
        xr_h = hx1 - (shrink_ratio*span_h)*t
     do px_h = 0, n_layer_h-1
        ntotal      = ntotal + 1
        x(1,ntotal) = xr_h - (n_layer_h-1 - px_h)*dx
        x(2,ntotal) = yrow_h
        house_flag(ntotal) = 1
      enddo
     enddo
    end if
  enddo

  ! 下一排从“本排底横梁顶面 + 间隙”起步，实现柱子落在下排梁上
  if (row_id < n_rows-1) then
     current_y_base = y_top_h + (n_layer_h-1)*dx + 0.1d0*dx
  end if

enddo

! 原：write(*,*) '  House particles generated. Current ntotal = ', ntotal
house_count = ntotal - ntotal_before_house
write(*,*) '  House particles generated: ', house_count
write(*,*) '  Current ntotal           : ', ntotal

! 在生成房屋粒子的部分后面添加：
if (.not.house_initialized) then
    n_house_total = 0
    do i = ntotal_before_house + 1, ntotal
        if (house_flag(i) == 1) then
            n_house_total = n_house_total + 1
            house_particles(n_house_total) = i
        endif
    enddo
    house_initialized = .true.
    write(*,*) 'Initialized house tracking for ', n_house_total, ' particles'
endif


! ====================== 初始化粒子属性 ======================
      do i = 1, ntotal
          ! 基本属性
        EE(i)=4e9!!!!!!!!!弹性模量
        rho (i)=2700.
        miu(i)=0.25
        coh(i)=26e6
        fai(i)=20.!!!!!!!!内摩擦角
        KL(i)=25e6!!!!!!!!抗拉强度
          wd(i) = 10.0
          vx(1, i) = 0.0
          vx(2, i) = 0.0
          hsml(i) =dx ! 光滑核半径略大于粒子间距
          mass(i) = rho(i) * hsml(i)**2
          p(i) = 0.0
          u(i) = 357.1
          itype(i) = 1        ! 基质粒子
          stype(i) = 0        ! 基质粒子
          dtype(i) = 1        ! 非边界粒子
      enddo
    ! ====================== 为房屋粒子重新赋值材料属性 ======================
      do i = ntotal_before_house + 1, ntotal
          if (house_flag(i) == 1) then
              EE(i)   = 3e9    ! 弹性模量
              rho(i)  = 1800.  ! 密度
              miu(i)  = 0.2    ! 泊松比
              coh(i)  = 60e6   ! 内聚力
              fai(i)  = 30.    ! 内摩擦角
              KL(i)   = 40e6   ! 抗拉强度
              ! 重新计算质量（因为密度改变了）
              mass(i) = rho(i) * hsml(i)**2
              itype(i) = 1        ! 基质粒子
          endif
      enddo


! ====================== 生成多组节理 ======================
      write(*,*) '  Generating joints...'

      ! 计算边坡面积用于确定节理数量

      area_slope = (slope_end_x - slope_start_x) * slope_height / 2.0  ! 斜坡面积
      area_slope = area_slope + top_length * slope_height  ! 加上坡顶面积

A_slope = slope_end_y - slope_start_y
B_slope = slope_start_x - slope_end_x
C_slope = slope_end_x * slope_start_y - slope_start_x * slope_end_y
denom_slope = sqrt(A_slope**2 + B_slope**2)
if (denom_slope < 1e-10) denom_slope = 1e-10  ! 避免除以零
do k = 1, n_joint_sets
    ! 计算该组节理的数量
    n_joints = nint(joint_density(k) * area_slope)
    write(*,*) '  Generating ', n_joints, ' joints for set ', k, ' with angle ', joint_angles(k)

    ! 设置边坡周边的排除距离
    boundary_exclusion = 0.! 设置你想要排除的距离，单位与模型一致

    ! 计算x方向网格数量 (确保至少1个)
    grid_nx = nint(sqrt(n_joints * (top_end_x - slope_start_x) / (top_base_y - base_top_y)))
    grid_dx = (top_end_x - slope_start_x) / grid_nx

    ! 计算y方向网格数量
    grid_ny = nint(sqrt(n_joints * (top_end_x - slope_start_x) / (top_base_y - base_top_y)))
    grid_dy = (top_base_y - base_top_y) / grid_ny

    ! 生成均匀分布的节理中心点
    do jx = 1, grid_nx
        do jy = 1, grid_ny
            ! 计算网格中心坐标
            center_x = slope_start_x + (jx - 0.5) * grid_dx
            center_y = base_top_y + (jy - 0.5) * grid_dy

            ! 确保不超过最大节理数量
            if ((jx-1)*grid_ny + jy > n_joints) cycle

            ! 检查是否在边坡周边排除区域内
            ! 左边界的排除区域
!            if (center_x < slope_start_x + boundary_exclusion) cycle
            ! 右边界的排除区域
            if (center_x > top_end_x - boundary_exclusion) cycle
            ! 底部边界的排除区域
!            if (center_y < base_top_y + boundary_exclusion) cycle
!            ! 顶部边界的排除区域
!            if (center_y > top_base_y - boundary_exclusion) cycle

            ! 检查是否靠近斜边 (点到直线的距离)
            dist_to_slope = abs(A_slope * center_x + B_slope * center_y + C_slope) / denom_slope
            if (dist_to_slope < boundary_exclusion) cycle

            ! 随机生成长度 (保留原有随机性)
            call random_number(rand_num)
            length = joint_min_length(k) + rand_num * (joint_max_length(k) - joint_min_length(k))

            ! 随机角度波动 (±10度)
            call random_number(rand_num)
            angle_rad = (joint_angles(k) + (rand_num - 0.5) * 0.) * 3.1415926 / 180.0

            ! 计算节理端点
            start_x = center_x - 0.5 * length * cos(angle_rad)
            start_y = center_y - 0.5 * length * sin(angle_rad)
            end_x = center_x + 0.5 * length * cos(angle_rad)
            end_y = center_y + 0.5 * length * sin(angle_rad)

            ! 检查节理端点是否超出排除区域
            if (start_x < slope_start_x + boundary_exclusion .or. &
                start_x > top_end_x - boundary_exclusion+15 .or. &
                start_y < base_top_y + boundary_exclusion .or. &
                start_y > top_base_y - boundary_exclusion .or. &
                end_x < slope_start_x + boundary_exclusion .or. &
                end_x > top_end_x - boundary_exclusion  .or. &
                end_y < base_top_y  .or. &
                end_y > top_base_y ) then
                cycle  ! 如果任何端点超出排除区域，跳过该节理
            endif

            ! 检查节理端点是否靠近斜边
            dist_start = abs(A_slope * start_x + B_slope * start_y + C_slope) / denom_slope
            dist_end = abs(A_slope * end_x + B_slope * end_y + C_slope) / denom_slope
!            if (dist_start < boundary_exclusion .or. dist_end < boundary_exclusion) then
!                cycle  ! 如果任何端点靠近斜边，跳过该节理
!            endif

            ! 标记节理附近的粒子
            do i = 1, ntotal
                ! 只处理斜坡和坡顶区域的粒子
                if (x(1,i) < slope_start_x .or. x(2,i) < base_top_y) cycle

                ! 计算点到节理线段的距离
                dist = point_to_line_distance(x(1,i), x(2,i), start_x, start_y, end_x, end_y)

                ! 如果在节理影响范围内
                if (dist < joint_thickness) then
                     if( x  (1,i)*tan(40./180*3.1415)<x(2,i)+54)then
                    coh(i)=0.
                   KL(i)=0.
                   stype(i)=1!!!!!!!!!!!!!!初始裂隙（传热）
                   itype(i)=4
                    joint_particles(k) = joint_particles(k) + 1
                endif
              endif
            enddo
        enddo
    enddo
    write(*,*) '  Joint set ', k, ': ', joint_particles(k), ' particles marked'
enddo
!   do i = 1, ntotal
!          ! 基本属性
!       if( x  (1,i)*tan(40./180*3.1415)>=x(2,i)+6)then
!           ! 基本属性
!        EE(i)=4e9!!!!!!!!!弹性模量
!        rho (i)=2700.
!        miu(i)=0.25
!        coh(i)=26e6
!        fai(i)=20.!!!!!!!!内摩擦角
!        KL(i)=25e6!!!!!!!!抗拉强度
!          wd(i) = 10.0
!          vx(1, i) = 0.0
!          vx(2, i) = 0.0
!          hsml(i) =dx ! 光滑核半径略大于粒子间距
!          mass(i) = rho(i) * hsml(i)**2
!          p(i) = 0.0
!          u(i) = 357.1
!          itype(i) = 1        ! 基质粒子
!          stype(i) = 0        ! 基质粒子
!          dtype(i) = 1        ! 非边界粒子
!          endif
!      enddo
! ====================== 设置边界条件 ======================
      ! 位移边界
      do i = 1, ntotal
          ! 左侧固定边界
          if (x(1,i) <2* dx) then
              dtype(i) = 2  ! 固定边界
               stype(i) = 2  ! 温度边界-绝热
          endif

          ! 底部固定边界
          if (x(2,i) < 2*dx) then
              dtype(i) = 3  ! 固定边界
               stype(i) = 2  ! 温度边界
          endif

          ! 右侧加载边界
          if (x(1,i) > total_length - 2*dx) then
              dtype(i) = 2  ! 加载边界
               stype(i) = 2  ! 温度边界
          endif
      enddo

    ! 温度边界（所有表面粒子）
      ! 温度边界（所有表面粒子）
      do i = 1, ntotal
          ! 1. 顶部水平边界
          if (x(2,i) > top_base_y - 2*dx) then
              stype(i) = 3  ! 温度边界输入温度
          ! 3. 斜坡边界
          elseif (x(1,i) >= slope_start_x .and. x(1,i) <= slope_end_x) then
              ! 计算理论斜坡高度
              y_slope = base_top_y + (x(1,i) - slope_start_x)*tan(slope_angle_rad)
              if (abs(x(2,i) - y_slope) < dx*5.) then
                  stype(i) = 3  ! 温度边界
              endif

          ! 4. 填土底部边界（新增部分）
          elseif (x(2,i) > base_top_y - 2*dx  .and. x(1,i) <= base_length) then
              stype(i) = 3  ! 温度边界
          endif
      enddo

      write(*,*) '  Particle initialization completed.'
      write(*,*) '  Total particles: ', ntotal
      write(*,*) '  Joint particles: ', sum(joint_particles)




      contains

      ! 计算点到线段距离的函数
      double precision function point_to_line_distance(px, py, x1, y1, x2, y2)
          double precision, intent(in) :: px, py, x1, y1, x2, y2
          double precision :: l2, t, xx, yy

          l2 = (x2 - x1)**2 + (y2 - y1)**2
          if (l2 == 0.0) then
              point_to_line_distance = sqrt((px - x1)**2 + (py - y1)**2)
              return
          endif

          t = max(0.0, min(1.0, ((px - x1)*(x2 - x1) + (py - y1)*(y2 - y1)) / l2))
          xx = x1 + t * (x2 - x1)
          yy = y1 + t * (y2 - y1)

          point_to_line_distance = sqrt((px - xx)**2 + (py - yy)**2)
      end function point_to_line_distance

end subroutine input
