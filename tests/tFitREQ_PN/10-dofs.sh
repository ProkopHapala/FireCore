dofSelection() {
    local file=$1
    local at R E
    local dof_typenames=()
    local dof_components=()
    local dof_names=()
    local dof_mins=()        # hard limit for min			
    local dof_maxs=()	     # hard limit for max			
    local dof_xlos=()	     # kick-in of lower regularization		
    local dof_xhis=()	     # kick-in of higher regularization	
    local dof_xstarts=()     # starting values for dofs
    local n_dofs=0
    # atoms ff
    for at in $atoms ; do
	((n_dofs++))
	((n_dofs++))
	dof_typenames+=( "$at"   "$at"  )
	dof_components+=("0"     "1"    )
	dof_names+=(     "$at.R" "$at.E")
	dof_mins+=(      "0.01"  "1e-9" )
	dof_maxs+=(      "10.0"  "10.0" )
	dof_xlos+=(      "0.5"   "0.01" )
	dof_xhis+=(      "5.0"   "1.0"  )
	R=`grep "^$at " $file | awk '{print $10}'`
	E=`grep "^$at " $file | awk '{print sqrt($11)}'` # FireCore stores sqrt(eps)
        if [ -z "$R" ] || [ -z "$E" ] ; then
            echo "ERROR: missing R/E for $at in $file" >&2
            return 1
        fi
	dof_xstarts+=("$R" "$E")
    done
    for (( d=0 ; d < n_dofs ; d++ )) ; do
	echo "${dof_typenames[$d]} ${dof_components[$d]} ${dof_mins[$d]} ${dof_maxs[$d]} ${dof_xlos[$d]} ${dof_xhis[$d]} 0.0 0.0 0.0 ${dof_xstarts[$d]} 1.0"
    done
}
