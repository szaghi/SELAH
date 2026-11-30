print '(A)', '     t   energy / energy(0): decay=     explicit'
do step=0, NSTEPS, NSTEPS / 16
   do run=1, 2
      col(run) = '      stopped'
      if (energy(step,run) >= 0._R_P) write(col(run), '(ES13.3)') energy(step,run) / energy(0,run)
   enddo
   print '(F6.3,A28,A13)', step * dt, col
enddo
print '(A)', 'explicit, step by step until it stops:'
print '(4ES11.3)', pack(energy(1:,2), energy(1:,2) >= 0._R_P) / energy(0,2)
do run=1, 2
   if (blowup(run) > 0) then
      print '(A,I0,A,F6.4)', trim(merge('decay=:  ', 'explicit:', run == 1))// &
            ' the energy passed 1e6 times its start at step ', blowup(run), ', t = ', blowup(run) * dt
   else
      print '(A,F6.4,A,ES9.2)', trim(merge('decay=:  ', 'explicit:', run == 1))// &
            ' bounded: largest energy / energy(0) ', maxval(energy(:,run)) / energy(0,run), &
            ', at t = 1 ', energy(NSTEPS,run) / energy(0,run)
   endif
enddo
if (blowup(2) == 0) error stop 'decay_layer: the explicit run did not blow up'
if (blowup(1) > 0 .or. maxval(energy(:,1)) > energy(0,1)) error stop 'decay_layer: the energy grew with decay='
if (energy(NSTEPS,1) > 1.e-2_R_P * energy(0,1)) error stop 'decay_layer: the layer did not absorb the pulse'
