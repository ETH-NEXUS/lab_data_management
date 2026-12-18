import { defineStore } from 'pinia'
import { ref } from 'vue'
import { useStorage } from '@vueuse/core'
import {
  getKimaiUpdateEndpoint,
  KIMAI_PROJECTS_ENDPOINT,
  KIMAI_PROJECTS_ERROR_MESSAGE,
  KIMAI_UPDATE_ERROR_MESSAGE,
  type KimaiProject,
  type KimaiProjectsResponse,
  type KimaiUpdateResponse,
} from '~/types/kimai'
import { requestApiData } from '~/utils/apiRequests'

const sortKimaiProjects = (projects: KimaiProject[]): KimaiProject[] => {
  const currentYear = new Date().getFullYear().toString()

  return [...projects].sort((a, b) => {
    const aContainsYear = a.name.includes(currentYear)
    const bContainsYear = b.name.includes(currentYear)

    if (aContainsYear && !bContainsYear) return -1
    if (!aContainsYear && bContainsYear) return 1
    return a.name.localeCompare(b.name)
  })
}

const mapKimaiProjects = (projects: KimaiProject[]): KimaiProject[] =>
  projects.map((project) => ({
    ...project,
    value: project.name,
    label: project.name,
  }))

export const useKimaiStore = defineStore('kimaiStore', () => {
  // Persist list across reloads (replacement for pinia-persist in this Nuxt setup).
  const kimaiProjects = useStorage<KimaiProject[]>('kimai-projects', [])

  const isLoading = ref(false)
  const isUpdatingInfo = ref(false)
  const error = ref<string | null>(null)

  const getKimaiProjects = async (): Promise<KimaiProject[]> => {
    isLoading.value = true
    error.value = null

    try {
      const data = await requestApiData<KimaiProjectsResponse>(
        KIMAI_PROJECTS_ENDPOINT,
        { method: 'GET' },
        KIMAI_PROJECTS_ERROR_MESSAGE,
      )

      const preparedProjects = mapKimaiProjects(data.projects ?? [])
      kimaiProjects.value = sortKimaiProjects(preparedProjects)
      return kimaiProjects.value
    } catch (err: unknown) {
      error.value = err instanceof Error ? err.message : KIMAI_PROJECTS_ERROR_MESSAGE
      throw err
    } finally {
      isLoading.value = false
    }
  }

  const updateKimaiInfo = async (projectId: number): Promise<KimaiUpdateResponse> => {
    isUpdatingInfo.value = true

    try {
      const data = await requestApiData<KimaiUpdateResponse>(
        getKimaiUpdateEndpoint(projectId),
        { method: 'POST' },
        KIMAI_UPDATE_ERROR_MESSAGE,
      )

      await initialize()
      return data
    } finally {
      isUpdatingInfo.value = false
    }
  }

  const initialize = async (): Promise<void> => {
    if (kimaiProjects.value.length === 0) {
      await getKimaiProjects()
    }
  }

  return {
    kimaiProjects,
    isLoading,
    isUpdatingInfo,
    error,
    getKimaiProjects,
    updateKimaiInfo,
    initialize,
  }
})
