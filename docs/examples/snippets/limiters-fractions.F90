print '(A,*(F7.4))', SCHEME//' f_k =', [(st%stage_euler_fraction(k), k=1, st%stages())]
print '(A,F7.4,A,F9.6)', repeat(' ', len(SCHEME))//' C   =', st%ssp_coefficient(), ',  C max f_k =', &
      st%ssp_coefficient() * maxval([(st%stage_euler_fraction(k), k=1, st%stages())])
