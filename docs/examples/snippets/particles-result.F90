call companion(.true., g)                                         ! stage currents: lookahead + stage_current
call companion(.false., g)                                        ! the stage particles' own current, deposited
ns = size(g, 1) - 1
print '(A)', SCHEME//', 64 particles, Gauss residual max |dE/dx - rho| at each stage state and after each step'
print '(A,I0,A)', 'step  stage currents: < 1e-12 at stages 1-', ns, ', step   direct deposit: largest'
do step=1, NSTEPS
   write(flags, '(*(L2))') g(:,step,1) < TOL
   print '(I4,2X,A24,ES26.3)', step, flags, maxval(g(:,step,2))
enddo
ok = all(g(:,:,1) < TOL)
print '(A,L1)', 'stage currents: Gauss''s law at every stage and step: ', ok
call boris(gb)
print '(A,L1)', 'Boris pusher (selah_push): Gauss''s law after every step: ', all(gb < TOL)
if (.not. ok) error stop 'particles: Gauss''s law broken at a stage'
if (.not. all(gb < TOL)) error stop 'particles: Gauss''s law broken by the Boris step'
