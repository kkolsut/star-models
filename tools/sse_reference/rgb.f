      PROGRAM rgb
* T_eff on the giant branch from the SSE radius fit R_GB(M, L), Z = 0.02.
      implicit none
      integer i,j
      real*8 z,zpars(20),m,l,r,teff,rgbf,masses(3),logl(3)
      external rgbf
      data masses /1.d0,1.5d0,2.d0/
      data logl /1.5d0,2.d0,2.5d0/
      z = 0.02d0
      call zcnsts(z,zpars)
      write(*,'(a)') '#  M  log L   R_GB   T_eff'
      do i = 1,3
         do j = 1,3
            m = masses(i)
            l = 10.d0**logl(j)
            r = rgbf(m,l)
            teff = 5772.d0*(l/r**2)**0.25d0
            write(*,'(f5.2,f6.2,f9.3,f9.1)') m,logl(j),r,teff
         enddo
      enddo
      end
