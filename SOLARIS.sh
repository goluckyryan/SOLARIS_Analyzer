#!/bin/bash
#========== this script define the SOLARISANADIR as global env.

unset SOLARISANADIR

SOURCE=${BASH_ARGV[0]}
PCName=$(uname -n)
if [ $(uname -n) == "solaris-daq" ]; then
  SOLARISANADIR=~/Analysis
else
  ABSPATH=$(realpath ${SOURCE})
  SOLARISANADIR=$(dirname ${ABSPATH})
fi

export SOLARISANADIR


export PATH=$PATH:$SOLARISANADIR/armory:$SOLARISANADIR/cleopatra:$SOLARISANADIR/SolFormat

if [[ $- == *i* || -t 1 ]]; then
  echo "####### set global variable SOLARISANADIR = ${SOLARISANADIR}"
  echo "####### add ${SOLARISANADIR}/armory into PATH"
  echo "####### add ${SOLARISANADIR}/cleopatra into PATH"
  echo "####### add ${SOLARISANADIR}/SolFormat into PATH"
fi

###########################

if [[ $- == *i* || -t 1 ]]; then
  echo "####### Define BASH Alias and Functions for SOLARIS"
  echo "           2Working = goto the working directory"
  echo "   ShowRunTimeStamp = show Run Timestamp"
  echo "        ShowRunSize = show Run Size"
  echo "  Solaris <Tab><Tab> = list commands / options with their help"
fi

#========== Tab completion for `Solaris`: the candidates and their help come from Solaris itself
#           (`Solaris __complete`), so new commands and options complete without editing this file.
#           Tab completes; a second Tab lists the choices with a one-line help each.
_Solaris_complete() {
  local cur=${COMP_WORDS[COMP_CWORD]} out
  mapfile -t out < <(Solaris __complete "${COMP_TYPE:-9}" "${COLUMNS:-80}" "$COMP_CWORD" "${COMP_WORDS[@]}" 2>/dev/null)
  COMPREPLY=()
  case ${out[0]} in
    files)
      compopt -o filenames
      if [[ ${out[1]} == "*" ]]; then
        mapfile -t COMPREPLY < <(compgen -f -- "$cur")
      else
        local had_extglob=0
        shopt -q extglob && had_extglob=1
        shopt -s extglob
        mapfile -t COMPREPLY < <(compgen -d -- "$cur"; compgen -f -X "!${out[1]}" -- "$cur")
        (( had_extglob )) || shopt -u extglob
      fi ;;
    words|list)
      compopt -o nosort 2>/dev/null
      COMPREPLY=("${out[@]:1}") ;;
  esac
}
complete -F _Solaris_complete Solaris

alias 2Working='cd ${SOLARISANADIR}/working'
alias ShowRunTimeStamp='cat $SOLARISANADIR/data_raw/RunTimeStamp.dat'

function ShowRunSize {
  if [ $# -ne 1 ]; then
  	echo 'Please set run number '
    return 0
  fi
  local info
  info=$("$SOLARISANADIR/armory/Solaris" expinfo --shell) || return 1   # data_raw/expInfo.jsonc
  eval "$info"
  RUN=$1
  if [ ${RUN} = "latest" ]; then
    RUN=${runID}
  fi
  runLen=${#RUN}
  if [ ${runLen} -eq 1 ]; then
    RUN="00"${RUN}
  elif [ ${runLen} -eq 2 ]; then
    RUN="0"${RUN}
  fi
  du -hc $SOLARISANADIR/data_raw/${expName}_${RUN}_*.sol
}
