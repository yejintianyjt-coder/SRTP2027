!! ======================================================================
!! [中文导读] ndenit.f (SWAT2012) —— 基于充气孔隙度 void 的反硝化子程序
!! [说明] 计算 vof = 1/(1+(void/0.04)^5) 与指数脱氮 wdn = sol_no3 * (1 - exp(-cdn*cdg*vof*sol_cbn))。
!! ======================================================================
      subroutine ndenit(k,j,cdg,wdn,void)
!!    this subroutine computes denitrification 

	use parm
	integer :: k,j
	real*8 :: cdg, wdn, void

      wdn = 0.
	vof = 1. / (1. + (void/0.04)**5)
	wdn = sol_no3(k,j) * (1. - Exp(-cdn(j) * cdg * vof * sol_cbn(k,j)))
	sol_no3(k,j) = sol_no3(k,j) - wdn

	return
	end