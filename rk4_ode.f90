! ============================================================================
!  以經典四階 Runge-Kutta (RK4) 求解 n 階常微分方程式初值問題
!      y^(n) = f(x, y, y', ..., y^(n-1))
!  作法：令 u(1)=y, u(2)=y', ..., u(n)=y^(n-1)，化為一階聯立方程組
!      u(i)' = u(i+1)  (i<n),    u(n)' = f(x,u)
!
!  驗算：(1) 與解析解比較
!        (2) 步長逐次減半，觀察收斂階數是否趨近 4
!        (3) 殘差：對數值解做五點中央差分，代回原方程式 (不需解析解)
! ============================================================================
module rk4_mod
  use, intrinsic :: iso_fortran_env, only: dp => real64
  implicit none
  abstract interface
     function ode_f(x, u) result(r)      ! 最高階導數
       import :: dp
       real(dp), intent(in) :: x, u(:)
       real(dp) :: r
     end function
     function exact_f(x) result(r)       ! 解析解
       import :: dp
       real(dp), intent(in) :: x
       real(dp) :: r
     end function
  end interface
contains

  function deriv(f, x, u) result(du)
    procedure(ode_f) :: f
    real(dp), intent(in) :: x, u(:)
    real(dp) :: du(size(u))
    integer :: n
    n = size(u)
    du(1:n-1) = u(2:n)
    du(n)     = f(x, u)
  end function

  ! 從 x0 積分到 x1，共 m 步；us(:,k) 為第 k 步的 (y, y', ...)
  subroutine rk4_solve(f, x0, x1, u0, m, xs, us)
    procedure(ode_f) :: f
    real(dp), intent(in) :: x0, x1, u0(:)
    integer,  intent(in) :: m
    real(dp), allocatable, intent(out) :: xs(:), us(:,:)
    real(dp), dimension(size(u0)) :: k1, k2, k3, k4, u
    real(dp) :: h, x
    integer  :: k
    allocate(xs(0:m), us(size(u0), 0:m))
    h = (x1 - x0) / m
    xs(0) = x0;  us(:,0) = u0
    do k = 1, m
       x  = xs(k-1);  u = us(:,k-1)
       k1 = deriv(f, x,         u)
       k2 = deriv(f, x + h/2,   u + h/2*k1)
       k3 = deriv(f, x + h/2,   u + h/2*k2)
       k4 = deriv(f, x + h,     u + h*k3)
       us(:,k) = u + h/6*(k1 + 2*k2 + 2*k3 + k4)
       xs(k)   = x0 + k*h
    end do
  end subroutine

  ! 最大殘差 |u'(差分) - F(x,u)|，涵蓋所有分量，最後一個分量即原 ODE
  function max_residual(f, xs, us) result(rmax)
    procedure(ode_f) :: f
    real(dp), intent(in) :: xs(0:), us(:,0:)
    real(dp) :: rmax, h, d(size(us,1))
    integer  :: k, m
    m = ubound(xs,1);  h = (xs(m) - xs(0)) / m
    rmax = 0
    do k = 2, m-2
       d = (us(:,k-2) - 8*us(:,k-1) + 8*us(:,k+1) - us(:,k+2)) / (12*h)
       rmax = max(rmax, maxval(abs(d - deriv(f, xs(k), us(:,k)))))
    end do
  end function

  subroutine run_case(title, f, exact, x0, x1, u0, ok)
    character(*), intent(in) :: title
    procedure(ode_f)   :: f
    procedure(exact_f) :: exact
    real(dp), intent(in)  :: x0, x1, u0(:)
    logical,  intent(out) :: ok
    integer, parameter :: nlev = 5
    real(dp), allocatable :: xs(:), us(:,:)
    real(dp) :: err, err_prev, p, res
    integer  :: k, m, lev

    print '(/,a)', repeat('=', 74)
    print '(a)', title
    print '(a)', repeat('=', 74)

    m = 100
    call rk4_solve(f, x0, x1, u0, m, xs, us)
    print '(a,f7.4)', 'Solution table, h =', (x1-x0)/m
    print '(a8,2a20,a14)', 'x', 'y (RK4)', 'y (exact)', '|error|'
    do k = 0, m, m/10
       print '(f8.3,2f20.12,es14.3)', xs(k), us(1,k), exact(xs(k)), &
            abs(us(1,k) - exact(xs(k)))
    end do

    print '(/,a)', 'Checks: max error vs exact, observed order, ODE residual'
    print '(a8,a12,a14,a10,a14)', 'steps', 'h', 'max|error|', 'order', 'max|resid|'
    p = 0;  err_prev = 0;  m = 25
    do lev = 1, nlev
       call rk4_solve(f, x0, x1, u0, m, xs, us)
       err = 0
       do k = 0, m
          err = max(err, abs(us(1,k) - exact(xs(k))))
       end do
       res = max_residual(f, xs, us)
       if (lev == 1) then
          print '(i8,f12.6,es14.3,a10,es14.3)', m, (x1-x0)/m, err, '-', res
       else
          p = log(err_prev/err) / log(2.0_dp)
          print '(i8,f12.6,es14.3,f10.3,es14.3)', m, (x1-x0)/m, err, p, res
       end if
       err_prev = err;  m = 2*m
    end do
    ok = err < 1e-7_dp .and. abs(p - 4) < 0.2_dp .and. res < 1e-5_dp
    print '(a)', 'Result: '//trim(merge('PASS', 'FAIL', ok))
  end subroutine
end module rk4_mod

module problems
  use rk4_mod, only: dp
  implicit none
contains
  ! 題 1 (二階)：y'' + 2y' + 5y = 10 cos x,  y(0)=3, y'(0)=0
  function f2(x, u) result(r)
    real(dp), intent(in) :: x, u(:)
    real(dp) :: r
    r = 10*cos(x) - 2*u(2) - 5*u(1)
  end function
  function e2(x) result(r)
    real(dp), intent(in) :: x
    real(dp) :: r
    r = exp(-x)*cos(2*x) + 2*cos(x) + sin(x)
  end function

  ! 題 2 (三階非線性)：y y''' = 3 y' y'',  y(0)=1, y'(0)=-1, y''(0)=2
  function f3(x, u) result(r)
    real(dp), intent(in) :: x, u(:)
    real(dp) :: r
    r = 3*u(2)*u(3)/u(1) + 0*x           ! 自治方程，不含 x
  end function
  function e3(x) result(r)
    real(dp), intent(in) :: x
    real(dp) :: r
    r = 1/(1 + x)
  end function

  ! 題 3 (四階)：y'''' + 5y'' + 4y = 4x + 10 e^x
  !              y(0)=2, y'(0)=4, y''(0)=0, y'''(0)=-7
  function f4(x, u) result(r)
    real(dp), intent(in) :: x, u(:)
    real(dp) :: r
    r = 4*x + 10*exp(x) - 5*u(3) - 4*u(1)
  end function
  function e4(x) result(r)
    real(dp), intent(in) :: x
    real(dp) :: r
    r = cos(x) + sin(2*x) + x + exp(x)
  end function
end module problems

program main
  use rk4_mod
  use problems
  implicit none
  logical :: ok(3)
  call run_case("[1] 2nd order: y'' + 2y' + 5y = 10 cos x;  y(0)=3, y'(0)=0", &
       f2, e2, 0.0_dp, 5.0_dp, [3.0_dp, 0.0_dp], ok(1))
  call run_case("[2] 3rd order: y y''' = 3 y' y'';  y(0)=1, y'(0)=-1, y''(0)=2", &
       f3, e3, 0.0_dp, 2.0_dp, [1.0_dp, -1.0_dp, 2.0_dp], ok(2))
  call run_case("[3] 4th order: y'''' + 5y'' + 4y = 4x + 10 e^x;  "// &
       "y..y'''(0) = 2, 4, 0, -7", &
       f4, e4, 0.0_dp, 2.0_dp, [2.0_dp, 4.0_dp, 0.0_dp, -7.0_dp], ok(3))
  print '(/,a,i0,a)', 'Overall: ', count(ok), ' / 3 passed'
  if (.not. all(ok)) error stop 1
end program main
