# Tests du calcul de la pression et de la hauteur. Ils utilisent les donnees de test de vgrid et
# sont sautes si $ECCI_DATA_DIR/vgrid/b_6.5/data n'est pas disponible.

add_executable(test_vcoord EXCLUDE_FROM_ALL test_vcoord.c ${CMAKE_SOURCE_DIR}/src/xrec/rec/main/vcoord.c)
target_include_directories(test_vcoord PRIVATE ${CMAKE_SOURCE_DIR}/src/xrec/include)
target_link_libraries(test_vcoord PRIVATE vgrid::vgrid rmn::rmn m)
add_dependencies(test_execs test_vcoord)

function(ajouter_test nom)
   add_test(NAME vcoord_${nom} COMMAND test_vcoord ${ARGN})
   set_tests_properties(vcoord_${nom} PROPERTIES SKIP_RETURN_CODE 77)
endfunction()

# Comparaison avec la pression PX du modele :  fichier  px  kind
ajouter_test(1002 dm_1002_from_model_run px 1)
foreach(vcode 5001 5002 5003 5004 5005 5100 5999)
   ajouter_test(${vcode} dm_${vcode}_from_model_run px 5)
endforeach()

ajouter_test(autre_grille dm_5005_from_model_run grille 5)

# Hauteurs comparees au GZ du modele, et PX pour les coordonnees de hauteur :
#    fichier  gz  kind
#    fichier  fourni  PX ou GZ  kind  nomvar  absents attendus  a effacer
foreach(type NON_SLEVE SLEVE)
   foreach(vcode 21001 21002)
      ajouter_test(${vcode}_${type}_hauteur dm_${vcode}_from_model_run_${type} gz 21)
   endforeach()
   foreach(nomvar TT UU GZ)
      ajouter_test(21001_${type}_${nomvar} dm_21001_from_model_run_${type} fourni PX 21 ${nomvar} 0)
   endforeach()
   foreach(nomvar TT UU)
      ajouter_test(21002_${type}_${nomvar} dm_21002_from_model_run_${type} fourni PX 21 ${nomvar} 0)
   endforeach()
   ajouter_test(21002_${type}_GZ dm_21002_from_model_run_${type} fourni PX 21 GZ 79)
endforeach()
ajouter_test(21001_un_PX_oublie dm_21001_from_model_run_NON_SLEVE fourni PX 21 TT 1 1)
ajouter_test(21001_ME_autre_date dm_21001_from_model_run_SLEVE topo date)
ajouter_test(21001_ME_sans_MELS  dm_21001_from_model_run_SLEVE topo MELS)

# GZ, pour les coordonnees de pression
ajouter_test(GZ_hybride    sample_out_lewis_small.fstd fourni GZ 5 GZ 0)
ajouter_test(5005_sans_GZ  dm_5005_from_model_run fourni GZ 5 TT 20)
ajouter_test(1002_sans_GZ  dm_1002_from_model_run fourni GZ 1 TT 28)

# Fichiers partiels :  fichier  partiel  kind  code (voir vcoord.h)  nomvar oublies
ajouter_test(sigma_sans_descripteur dm_1001_from_model_run partiel 1 2)
ajouter_test(1002_sans_PT_HY        dm_1002_from_model_run partiel 1 2 PT HY)
# PT ou HY suffit pour 1002
ajouter_test(1002_sans_PT           dm_1002_from_model_run partiel 1 0 PT)
ajouter_test(1002_sans_HY           dm_1002_from_model_run partiel 1 0 HY)
ajouter_test(5001_sans_HY           dm_5001_from_model_run partiel 5 2 HY)
ajouter_test(5005_sans_toctoc       dm_5005_from_model_run partiel 5 2 !!)
ajouter_test(5005_sans_P0           dm_5005_from_model_run partiel 5 3 P0)
ajouter_test(5100_sans_P0LS         dm_5100_from_model_run partiel 5 4 P0LS)
ajouter_test(21001_sans_toctoc      dm_21001_from_model_run_NON_SLEVE partiel 21 2 !!)
ajouter_test(21001_sans_ME          dm_21001_from_model_run_NON_SLEVE partiel 21 3 ME)
ajouter_test(21001_sans_MELS        dm_21001_from_model_run_SLEVE partiel 21 4 MELS)
