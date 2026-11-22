program main
  use const_def; use neu_def; use mod_neu
  real(dp) :: T, rho, abar, zbar, loss(5), src(5,5)
  logical :: flags(5)
  integer :: info
  flags = .true.; flags(reco_neu_type) = .false.
  do
    read(*,*,end=10) rho, T, abar, zbar
    call neutrinos(T, log10(T), rho, log10(rho), abar, zbar, 7.5d0, flags, loss, src, info)
    write(*,'(5es24.15)') src(pair_neu_type,1), src(phot_neu_type,1), src(plas_neu_type,1), src(brem_neu_type,1), loss(1)
  end do
10 continue
end program
