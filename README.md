# 🧬 Visualizador MSA - Frontend Streamlit

Una aplicación web frontend desarrollada en Streamlit para el análisis visual e interactivo de alineamientos múltiples de secuencias de proteínas. Se conecta a un backend Flask para procesar secuencias sin alinear y generar análisis completos.

## 📋 Descripción del Frontend

Esta aplicación Streamlit permite a los usuarios cargar secuencias de proteínas sin alinear, enviarlas a un backend para alineamiento, y visualizar los resultados con herramientas interactivas de análisis bioinformático.

## 🏗️ Arquitectura Frontend (`proyecto.py`)

### Componentes Principales
- **Interfaz de usuario** intuitiva con Streamlit
- **Comunicación con backend** via requests HTTP
- **Visualizaciones** interactivas con Plotly y Matplotlib
- **Análisis estadístico** en tiempo real
- **Sistema de pestañas** para comparar algoritmos
- **Gestión de estado** con session_state

## 🚀 Características Principales

### 🔬 Procesamiento de Secuencias
- ✅ Carga de archivos FASTA sin alinear
- ✅ Conexión automática al backend
- ✅ Procesamiento con algoritmos MUSCLE y MSA
- ✅ Manejo de errores y validación

### 🎨 Visualizaciones Avanzadas
- **Esquemas de coloración múltiples:**
  - 🌈 **Clustal**: Coloración clásica por tipo de aminoácido
  - 💧 **Hydrophobicity**: Basado en propiedades hidrofóbicas
  - ⚗️ **Chemistry**: Según propiedades químicas
- **Visualización MSA**: Matriz interactiva de aminoácidos
- **Control de rango**: Selección de posiciones específicas
- **Exportación**: Imágenes PNG de alta calidad

### 📊 Análisis Estadísticos

#### 1. **Matriz de Identidad por Pares**
- Calcula el porcentaje de identidad entre todas las secuencias
- Heatmap interactivo con Plotly
- Tabla de datos exportable

#### 2. **Análisis de Mutaciones**
- Comparación contra secuencia de referencia seleccionable
- Detección automática de cambios de aminoácidos
- Listado detallado: posición, aminoácido original y mutante
- Distribución gráfica de mutaciones

#### 3. **Análisis de Conservación**
- Cálculo del score de conservación por posición (0-1)
- Basado en entropía de Shannon
- Gráfico de línea interactivo
- Identificación de regiones altamente conservadas (>0.8)
- Estadísticas resumidas

### 💾 Exportación y Descarga
- **Alineamientos**: Archivos FASTA de ambos algoritmos (MUSCLE y MSA)
- **Imágenes**: Visualizaciones MSA en formato PNG
- **Datos CSV**: Matrices de identidad y scores de conservación
- **Reportes**: Resumen completo del análisis en texto

## 🔧 Funciones Principales del Código

### 1. **Clase MSAAnalyzer**
```python
class MSAAnalyzer:
    def __init__(self, sequences)
    def parse_fasta_file(self, file_content)      # Parsea archivos FASTA
    def calculate_identity_matrix(self)           # Calcula identidad por pares
    def find_mutations(self, ref_seq_name)        # Detecta mutaciones
    def calculate_conservation(self)              # Analiza conservación
```

### 2. **Comunicación con Backend**
```python
def send_to_backend(uploaded_file)               # Envía archivo al backend
def decode_base64_to_fasta_content(base64_data)  # Decodifica respuesta
```

### 3. **Visualizaciones**
```python
def create_msa_visualization(sequences, color_scheme, start_pos, end_pos)
def render_analysis_tab(sequences, tab_name, color_scheme)
```

## 🎯 Flujo de Trabajo

### 1. **Carga de Archivo**
- Usuario sube archivo FASTA con secuencias sin alinear
- Sistema valida formato y muestra información del archivo
- Configuración de URL del backend en sidebar

### 2. **Procesamiento**
- Envío automático al backend Flask via POST request
- El backend ejecuta algoritmos MUSCLE y MSA
- Recepción de resultados en formato JSON base64
- Decodificación y almacenamiento en session_state

### 3. **Análisis Visual**
- **Pestaña MUSCLE**: Análisis completo del alineamiento MUSCLE
- **Pestaña MSA**: Análisis completo del alineamiento MSA
- Cada pestaña incluye:
  - Información general del alineamiento
  - Visualización colorida de la matriz MSA
  - Matriz de identidad por pares (heatmap)
  - Análisis de mutaciones
  - Gráfico de conservación por posición

### 4. **Interactividad**
- Selección de rango de posiciones para visualizar
- Múltiples esquemas de coloración
- Selección de secuencia de referencia para mutaciones
- Controles independientes para cada pestaña

### 5. **Exportación**
- Descarga directa de archivos FASTA alineados
- Exportación de imágenes de visualizaciones
- Datos tabulares en formato CSV
- Reportes de texto completos

## 🧮 Algoritmos y Cálculos

### **Identidad por Pares**
```python
matches = sum(1 for a, b in zip(seq1, seq2) if a == b and a != '-' and b != '-')
valid_positions = sum(1 for a, b in zip(seq1, seq2) if a != '-' or b != '-')
identity = (matches / valid_positions * 100)
```

### **Score de Conservación (Entropía de Shannon)**
```python
counter = Counter(amino_acids)
entropy = -sum((count/total) * np.log2(count/total) for count in counter.values())
conservation = 1 - (entropy / max_entropy)
```

### **Detección de Mutaciones**
```python
if ref_aa != seq_aa and ref_aa != '-' and seq_aa != '-':
    mutation = f"{ref_aa}{pos+1}{seq_aa}"
```

## 🎨 Esquemas de Coloración

### **Clustal** 🌈
- Coloración estándar por familias de aminoácidos
- Hidrofóbicos: azul, Básicos: rojo, Polares: verde

### **Hydrophobicity** 💧
- Basado en propiedades hidrofóbicas/hidrofílicas
- Gradiente de rojo (hidrofóbico) a azul (hidrofílico)

### **Chemistry** ⚗️
- Según propiedades químicas específicas
- Aromáticos, cargados, polares, apolares

## 📊 Métricas y Estadísticas

### **Información General**
- Número total de secuencias
- Longitud del alineamiento
- Longitud promedio sin gaps

### **Conservación**
- Score promedio de conservación (0-1)
- Posiciones altamente conservadas (>0.8)
- Posiciones variables (<0.5)

### **Mutaciones**
- Total de mutaciones detectadas
- Lista detallada por secuencia
- Distribución por posición

## 🛠️ Tecnologías Utilizadas

- **Streamlit**: Framework de aplicación web
- **Plotly**: Gráficos interactivos
- **Matplotlib**: Visualizaciones estáticas
- **Pandas**: Manipulación de datos
- **NumPy**: Cálculos numéricos
- **Requests**: Comunicación HTTP
- **Base64**: Codificación/decodificación

## ⚙️ Configuración y Uso

### **Requisitos**
```bash
pip install streamlit plotly matplotlib pandas numpy requests seaborn
```

### **Ejecución**
```bash
streamlit run proyecto.py
```

### **Configuración**
- URL del backend configurable desde sidebar
- Esquemas de coloración seleccionables
- Controles de rango personalizables

## 🔄 Gestión de Estado

El sistema utiliza `st.session_state` para mantener:
- Secuencias alineadas de ambos algoritmos
- Contenido FASTA decodificado
- Estado de procesamiento
- Persistencia entre interacciones

## 📱 Interfaz Responsiva

- Layout adaptable con columnas dinámicas
- Pestañas organizadas para fácil navegación
- Controles intuitivos con tooltips explicativos
- Mensajes de estado informativos y de error

Esta aplicación frontend proporciona una interfaz completa e intuitiva para el análisis bioinformático de secuencias, combinando potentes herramientas de visualización con análisis estadísticos rigurosos.