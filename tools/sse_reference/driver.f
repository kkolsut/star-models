      PROGRAM driver
* Reference values of the SSE fits (Hurley, Pols & Tout 2000) at Z = 0.02.
      implicit none
      integer i,kw
      real*8 z,zpars(20),m,mt,tm,tn,tscls(20),lums(10),GB(10)
      real*8 masses(9),mcheif,mcagbf,mcgbf,mc1
      external mcheif,mcagbf,mcgbf
      data masses /0.8d0,1.d0,1.5d0,2.d0,2.5d0,3.d0,5.d0,10.d0,15.d0/
      z = 0.02d0
      call zcnsts(z,zpars)
      write(*,'(a,3f10.5)') '# M_hook M_HeF M_FGB ', zpars(1),zpars(2),
     &     zpars(3)
      write(*,'(a)') '# M  t_MS[Myr] t_BGB t_HeI t_He  L_BGB L_HeI'//
     &  ' L_ZAHB/L_HeB L_BAGB  Mc_HeI Mc_BAGB'
      do i = 1,9
         m = masses(i)
         mt = m
         kw = 1
         call star(kw,m,mt,tm,tn,tscls,lums,GB,zpars)
         if(m.lt.zpars(2))then
            mc1 = mcgbf(lums(4),GB,lums(6))
         else
            mc1 = mcheif(m,zpars(2),zpars(10))
         endif
         write(*,'(f6.2,4(1x,1pe11.4),4(1x,1pe11.4),2(1x,0pf8.4))')
     &     m,tm,tscls(1),tscls(2),tscls(3),lums(3),lums(4),lums(5),
     &     lums(7),mc1,mcagbf(m)
      enddo
      end
