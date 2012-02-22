strrep () {
    printf -v f "+%${1}s+" ; printf "%s" "${f// /${2}}"
}

echo -e "$1`strrep $2 $3`$4"