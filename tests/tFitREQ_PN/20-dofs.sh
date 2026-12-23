dofSelection() {
    local dof_typenames=()
    local dof_components=()
    local dof_names=()
    local dof_mins=()        # hard limit for min			
    local dof_maxs=()	     # hard limit for max			
    local dof_xlos=()	     # kick-in of lower regularization		
    local dof_xhis=()	     # kick-in of higher regularization	
    local dof_xstarts=()     # starting values for dofs, note: E_*.R is a distance in Ang and E_*.H is an energy in eV
    local n_dofs=0
    # atoms_new
    for at in $atoms ; do
        # isotropic
        if [ $iHB -gt 0 ] ; then
            ((n_dofs++))
            dof_typenames+=("$at")
            dof_components+=("3")
            dof_names+=("$at.H")
            if [ ${at:0:1} == "H" ] ; then # hydrogens
                dof_mins+=("1e-9")
                dof_maxs+=("5.0")
                dof_xlos+=("0.1")
                dof_xhis+=("0.9")
                dof_xstarts+=("$Hstart_new")
            else # oxygens, nitrogens, ...
                dof_mins+=("-5.0")
                dof_maxs+=("-1e-9")
                dof_xlos+=("-0.9")
                dof_xhis+=("-0.1")
                dof_xstarts+=("-$Hstart_new")
            fi
        fi
        # epairs
        if [ $iEP -gt 0 ] ; then
            if [[ $epairsite == "epair" && ${at:0:1} == "H" ]] ; then continue ; fi
	    if [[ $at == "N5" || $at == "N6" || $at == "N7" ]] ; then continue ; fi
            ((n_dofs++))
            ((n_dofs++))
            dof_typenames+=("E_$at" "E_$at")
            dof_components+=("0" "3")
            dof_names+=("E_$at.R" "E_$at.H")
            if [ ${at:0:1} == "H" ] ; then # hydrogens
                dof_mins+=("1e-9" "1e-9")
                dof_maxs+=("10.0" "50.0")
                dof_xlos+=("0.1" "0.1" )
                dof_xhis+=("2.0" "10.0")
                dof_xstarts+=("$R0start_new" "$Hstart_new")
            else # oxygens, nitrogens, ...
                dof_mins+=("1e-9" "-50.0" )
                dof_maxs+=("10.0" "-1e-9" )
                dof_xlos+=("0.1" "-10.0" )
                dof_xhis+=("2.0" "-0.1" )
                dof_xstarts+=("$R0start_new" "-$Hstart_new")
            fi
        fi
    done
    for (( d=0 ; d < n_dofs ; d++ )) ; do
	echo "${dof_typenames[$d]} ${dof_components[$d]} ${dof_mins[$d]} ${dof_maxs[$d]} ${dof_xlos[$d]} ${dof_xhis[$d]} 0.0 0.0 0.0 ${dof_xstarts[$d]} 1.0"
    done
}
