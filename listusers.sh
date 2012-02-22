strrep () {
    printf -v f "%${1}s" ; printf "%s" "${f// /${2}}"
}
echo -e " +`strrep 16 -`+`strrep 51 -`+"
printf " | %-15s| %-50s|\n" "Linux name" "Full name"
echo -e " +`strrep 16 -`+`strrep 51 -`+"
awk -F":" '{ printf " | %-15s| %-50s|\n", $1, $5 }' /etc/passwd
echo -e " +`strrep 16 -`+`strrep 51 -`+"