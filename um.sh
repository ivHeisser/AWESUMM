if [ $# -lt 2 ]; then
    echo -e "At least 2 arguments should be passed. 1 - add/del modificator, 2 - username. 3 is optional - user's full name"
    echo -e "If more, only first 3 arguments will be taken"
else
    USERSCRATCH="/scratch/userscratch/$2"
    USERCOMMON="/scratch/usercommon"
    USERHOME="/home/${2}/"
    if [ "$1" == "add" ]; then
	echo -e "\033[1;36mCreating user '$2':\033[0m\t\t\c"
	useradd -m -g users $2 &>/dev/null
	if [ $? -gt 0 ]; then
	    echo -e "\033[1;31mError\033[0m"
	    echo -e "Can't create username '$2', probably already exists"
	else
	    echo -e "${2}123\n${2}123" | passwd $2 &> /dev/null
	    echo -e "\033[1;32mDone\033[0m"
	    echo -e "\033[1;36mCreating scratch folder:\033[0m\t\c"
	    mkdir -m 700 $USERSCRATCH
	    chown ${2}:users $USERSCRATCH
	    echo -e "\033[1;32mDone\033[0m"
	    echo -e "\033[1;36mCreating symlinks:\033[0m\t\t\c"
	    ln -s $USERSCRATCH ${USERHOME}scratch
	    ln -s $USERCOMMON ${USERHOME}common
	    echo -e "\033[1;32mDone\033[0m"
	    if [ "$3" != "" ]; then
		echo -e "\033[1;36mFull name setup:\033[0m\t\t\c"
		usermod -c "$3" $2
		echo -e "\033[1;32mDone\033[0m"
	    fi
	fi
    elif [ "$1" == "del" ]; then
	echo -e "\033[1;36mDeleating user '$2' and his homedir:\033[0m\t\c"
	userdel -r $2 &>/dev/null
	if [ $? -gt 0 ]; then
	    echo -e "\033[1;31mError\033[0m"
	    echo -e "Can't delete username '$2', probably doesn't exist"
	else
	    echo -e "\033[1;32mDone\033[0m"
	    echo -e "\033[1;36mDeleting user's scratch folder:\033[0m\t\t\c"
	    rm -rf $USERSCRATCH
	    echo -e "\033[1;32mDone\033[0m"
	fi
    else
	echo -e "First parameter should be either 'add' or 'del'"
    fi
fi
