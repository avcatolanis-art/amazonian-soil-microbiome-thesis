# Se carga desde 07_mantel_suelo_comunidades.R, con matrices verificadas.
requerir_paquetes("linkET")
quimica<-env[,names(vars),drop=FALSE]
cc<-linkET::correlate(quimica,method="spearman")
enlaces<-as.data.frame(rr[,.(spec=Reino,env=Variable,r,p=p_nominal)])
enlaces$spec<-factor(enlaces$spec,levels=c("Bacterias","Hongos"))
enlaces$rd<-cut(abs(enlaces$r),breaks=c(-Inf,.2,.4,Inf),labels=c("< 0,2","0,2 a < 0,4",">= 0,4"),right=FALSE)
enlaces$pd<-cut(enlaces$p,breaks=c(-Inf,.01,.05,Inf),labels=c("p < 0,01","0,01 <= p < 0,05","p >= 0,05"),right=FALSE)
enlaces$signo<-ifelse(enlaces$r<0,"Negativo","Positivo")
fig<-linkET::qcorrplot(cc,type="lower",diag=FALSE)+linkET::geom_square()+
 linkET::geom_couple(data=enlaces,mapping=aes(colour=pd,size=rd,linetype=signo),curvature=linkET::nice_curvature(),label.size=4.5,label.fontface=2,node.colour="#334553",node.fill="white",node.size=c(3,2))+
 scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",limits=c(-1,1),name="Spearman (suelo)")+
 scale_size_manual(values=c(.35,.8,1.3),drop=FALSE,name="|r| de Mantel")+
 scale_colour_manual(values=c("p < 0,01"="#287D64","0,01 <= p < 0,05"="#DA8B24","p >= 0,05"="#C1C6CC"),drop=FALSE,name="p de Mantel")+
 scale_linetype_manual(values=c(Negativo="dashed",Positivo="solid"),name="Signo de Mantel")+
 labs(title="Qu\\u00edmica del suelo y composici\\u00f3n de bacterias y hongos",
 subtitle="13 atributos qu\\u00edmicos | Nueve parcelas | Hellinger | 26 pruebas de Mantel",
 caption="Mapa: correlaciones de Spearman entre atributos del suelo. Conexiones: Mantel de cada reino con cada atributo.\nGrosor: |r|; color: p nominal unilateral; l\\u00ednea discontinua: r negativo. Se muestran todas las conexiones.\n9.999 permutaciones; sin ajuste por multiplicidad. Arena, limo y arcilla excluidos.\nAcidez: acidez intercambiable (H\\u207a + Al\\u00b3\\u207a); SAI: saturaci\\u00f3n de acidez intercambiable; CIC/CICE: capacidad de intercambio cati\\u00f3nico / efectiva; BT/SB: bases totales / saturaci\\u00f3n de bases.")+
 theme(plot.title=element_text(face="bold",size=15),plot.subtitle=element_text(size=11),plot.caption=element_text(hjust=0,size=9),
 axis.text=element_text(size=11,colour="#253746"),legend.position="right",legend.title=element_text(size=10),legend.text=element_text(size=9),plot.margin=margin(15,20,15,15))
guardar_figura(fig,"Figura_O2_Mantel_suelo_comunidades",34,27,objetivo="Objetivo_2")
saveRDS(list(correlaciones=cc,enlaces=enlaces,figura=fig),file.path(s$objetos,"O2_mantel_linkET_figura.rds"))
nombres_unidad<-unname(vars)
nombres_unidad[nombres_unidad=="Al (cmol(+)/kg)"]<-"Acidez intercambiable (cmol(+)/kg)"
tabla(data.table(Variable=names(vars),Nombre_unidad=nombres_unidad),"variables")
tabla(as.data.table(enlaces),"conexiones_figura")

# Cuatro paginas de distancias para conservar legibilidad.
pares[,Reino:=factor(reinos[Marcador],levels=c("Bacterias","Hongos"))]
grupos<-list(acidez=c("pH","Acidez","SAI"),carbono_intercambio=c("CO","CIC","CICE"),nutrientes=c("P","Ca","Mg","K","Na"),bases=c("BT","SB"))
for(g in names(grupos)) {
 d<-copy(pares[Variable%in%grupos[[g]]]);d[,Atributo:=factor(Variable,levels=grupos[[g]])]
 p<-ggplot(d,aes(Diferencia_edafica,Hellinger,colour=Tipo))+geom_point(size=1.6,alpha=.8)+
  facet_grid(Atributo~Reino,scales="free")+scale_colour_manual(values=c("Misma cobertura"="#384F63","Distinta cobertura"="#B7BFC8"))+
  tema_tesis(10)+labs(x="Diferencia ed\\u00e1fica (unidades de DE)",y="Disimilitud Hellinger",
  caption="36 pares dependientes de nueve parcelas; no se consideran 36 r\\u00e9plicas independientes.")
 guardar_figura(p,paste0("Figura_O2_S_Mantel_distancias_",g),25,8+5*length(grupos[[g]]),objetivo="Objetivo_2")
}
loo[,Reino:=factor(reinos[Marcador],levels=c("Bacterias","Hongos"))]
loo[,Atributo:=factor(Variable,levels=rev(names(vars)))]
lp<-ggplot(loo,aes(r,Atributo))+geom_vline(xintercept=0,colour="grey65",linetype=2)+
 geom_point(position=position_jitter(height=.10,width=0,seed=42),size=1.8,colour="#526774")+
 facet_wrap(~Reino)+coord_cartesian(xlim=c(-1,1))+tema_tesis(10)+labs(x="r de Mantel al excluir una parcela",y=NULL,
 caption="Nueve exclusiones por asociaci\\u00f3n. Rangos de sensibilidad, no intervalos de confianza.")
guardar_figura(lp,"Figura_O2_S_Mantel_sensibilidad",25,24,objetivo="Objetivo_2")
mp<-ggplot(coord,aes(longitude,latitude,colour=Cobertura,label=ParcelaUID))+geom_point(size=3)+
 ggrepel::geom_text_repel(seed=42,size=3)+scale_colour_manual(values=PALETA_COBERTURA)+coord_equal()+tema_tesis(10)+
 labs(x="Longitud",y="Latitud",caption="Coordenadas del suplemento de campo; posible estructura espacial compartida con cobertura.")
guardar_figura(mp,"Figura_O2_S_Mantel_ubicacion",20,15,objetivo="Objetivo_2")
