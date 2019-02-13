for n $(seq -f "%04g" $1 $3 $2); do
  echo "$1 $2 $3   $n"
  rm  results/*$n.vtk results/*$n.p*.res;
done
